# 增强型路径追踪器 (Enhanced Path Tracer)

基于 GAMES101 课程作业 HW7 扩展的高性能路径追踪渲染器，实现了 **GGX 微表面材质**、**Kulla-Conty 能量补偿**、**OpenMP 并行加速**，支持复杂场景的全局光照渲染。

![图片1：Cornell Box 场景 - GGX材质渲染结果](./1024x1024_spp128_GGX.png) 
*图片2：Cornell Box 场景 - GGX 材质渲染结果*
![图片1：Cornell Box 场景 - 漫反射材质渲染结果](./1024x1024_spp24_DIFFUSE.png) .
*图片1：Cornell Box 场景 - 漫反射材质渲染结果*

---

## 特性

- **完整的路径追踪管线**  
  直接光照 + 间接光照递归计算，支持俄罗斯轮盘赌 (Russian Roulette) 终止。

- **高性能加速结构**  
  基于 BVH (Bounding Volume Hierarchy) 的射线求交加速，支持 SAH 和朴素划分。

- **高级材质系统**  
  - **Diffuse (Lambertian)**：完美漫反射材质。  
  - **GGX 微表面材质**：  
    - 微平面 BRDF 完整实现：法线分布函数 D_GGX、几何遮蔽函数 G_GGX、菲涅尔项 F_GGX。  
    - **Kulla-Conty 能量补偿**：预计算 E(μ) 和 E_avg LUT，运行时插值补偿多次弹射损失的能量，保持能量守恒。  
    - 采样策略：**基于 NDF 的重要性采样** + 余弦加权采样混合，降低方差。

- **并行渲染**  
  使用 **OpenMP** 对屏幕像素和 LUT 预计算进行高度并行化。  
  CPU 占用率可达 90%，相比单线程版本性能提升 **6~8 倍**。

- **跨平台工程**  
  将原始基于 CMake/Linux 的代码迁移至 **Visual Studio 工程**，可一键编译运行。  
  使用 **Git** 进行版本管理，托管于 GitHub。

- **灵活的模型支持**  
  支持 OBJ 格式网格（带材质）、自定义球体、三角形面片。

---

## 构建与运行

### 环境要求
- **操作系统**：推荐Windows + Visual Studio
- **编译器**：Visual Studio 2022/2026（支持 OpenMP） 
- **依赖库**：无外部依赖（仅使用 C++ 标准库和 OpenMP）

### Windows (Visual Studio)
1. 打开项目根目录下的 `enhanced_path_tracer.slnx` 解决方案文件。
2. 配置为 `Release` 模式，确保 OpenMP 已启用（项目属性 → C/C++ → 语言 → OpenMP 支持 → 是）。
3. 生成解决方案。
4. 检查Kulla-Conty 预计算表`Data/kc_lut.bin`是否存在。若没有则先运行`KC_LUT_generator/KC_LUT_generator.cpp`生成LUT预计算表。
5. 运行 `enhanced_path_tracer/main.exe`。

---


## 文件结构

```
enhanced_path_tracer/
│
├── Data/                               # 预计算数据与工具
│   ├── kc_lut.bin                      # Kulla‑Conty LUT 二进制文件
│   └── verify_CK_LUT.py                # Python 脚本，可视化 E_avg 曲线
│
├── KC_LUT_generator/                   # LUT 预计算工具的独立 VS 工程
│   ├── KC_LUT_generator.cpp            # LUT 生成源码
│   ├── KC_LUT_generator.vcxproj        # VS 项目文件
│   └── ...                             # 其他 VS 工程辅助文件
│
├── enhanced_path_tracer/               # 主渲染器工程文件夹
│   ├── models/                         # OBJ 模型文件 (Cornell Box 等)
│   ├── Pictures_Generated/             # 渲染输出图片存放目录
│   ├── main.cpp                        # 程序入口，场景定义
│   ├── Scene.cpp / Scene.hpp           # 场景管理 & 路径追踪主循环
│   ├── Renderer.cpp / Renderer.hpp     # 渲染调度与 OpenMP 并行
│   ├── Material.cpp / Material.hpp     # 材质系统 (Diffuse/GGX/KC补偿)
│   ├── BVH.cpp / BVH.hpp               # BVH 加速结构
│   ├── Object.hpp / Sphere.hpp / Triangle.hpp / MeshTriangle
│   ├── Light.hpp / AreaLight.hpp       # 光源 (面光源)
│   ├── Vector.hpp / Ray.hpp / Bounds3.hpp / Intersection.hpp
│   ├── OBJ_Loader.hpp                  # OBJ 模型加载器 (单头文件)
│   └── enhanced_path_tracer.vcxproj    # 主工程 VS 项目文件
│
├── enhanced_path_tracer.slnx           # Visual Studio 解决方案文件
│
└── README.md                           # 项目说明文档 (本文件)
```

---

## 主要实现细节

### GGX BRDF
```cpp
// 法线分布函数 (NDF) - GGX
D = alpha² / (π * (cosθh²*(α²-1)+1)²)
// 几何函数 (Smith 方法)
G = G1(wi) * G1(wo)
// 菲涅尔 (Schlick 近似)
F = F0 + (1 - F0) * (1 - cosθ)^5
```

### Kulla-Conty 能量补偿
预计算表存储不同粗糙度和入射角下的 **E(μ)** 和平均能量 **E_avg**，运行时计算：
```
f_add = (F_avg * E_avg) / (1 - F_avg*(1-E_avg))
f_ms = (1 - E(wo))*(1 - E(wi)) / (π*(1 - E_avg))
补偿项 = f_add * f_ms
```

### 重要性采样
- **NDF 采样**：根据 GGX 分布采样微平面法向量，再反射得到出射方向。
- **混合采样**：以 50% 概率使用重要性采样，50% 使用余弦加权半球采样，PDF 相应混合。

### OpenMP 并行
- 外层循环 `#pragma omp parallel for collapse(2)` 遍历所有像素，动态调度。
- 预计算 LUT 时对粗糙度参数并行。
- 原子操作更新进度条，无竞争。

---

## 未来工作

- [ ] **修复 VNDF 重要性采样**：当前实现噪声高于 NDF 采样，需调试正确性。
- [ ] **MIS**：计划实现基于VNDF的多重重要性采样（Multiple Importance Sampling）


---

## 许可证

本项目仅供学习交流使用。原始 GAMES101 代码版权归原作者所有。扩展部分遵循 MIT 协议。

---

## 致谢

- [GAMES101 课程及作业框架](https://sites.cs.ucsb.edu/~lingqi/teaching/games101.html)
- [GGX 微表面模型](https://www.graphics.cornell.edu/~bjw/microfacetbsdf.pdf)