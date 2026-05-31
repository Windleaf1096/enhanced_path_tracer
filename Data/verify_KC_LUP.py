import struct
import numpy as np
import matplotlib.pyplot as plt

def read_kc_lut(filename):
    with open(filename, 'rb') as f:
        numRoughness = struct.unpack('i', f.read(4))[0]
        numMu = struct.unpack('i', f.read(4))[0]
        E_avg = struct.unpack(f'{numRoughness}f', f.read(numRoughness * 4))
        E_table = []
        for _ in range(numRoughness):
            row = struct.unpack(f'{numMu+1}f', f.read((numMu+1) * 4))
            E_table.append(row)
    return numRoughness, numMu, np.array(E_avg), np.array(E_table)

# 读取文件
numR, numMu, E_avg, E_table = read_kc_lut('kc_lut.bin')

# 1. 绘制 E_avg 随粗糙度变化曲线
roughness = np.linspace(0, 1, numR)
plt.figure(figsize=(12, 4))
plt.subplot(1, 2, 1)
plt.plot(roughness, E_avg, 'o-')
plt.xlabel('Roughness')
plt.ylabel('E_avg')
plt.title('Average Energy vs Roughness')
plt.grid(True)

# 2. 绘制不同粗糙度下的 E(μ)
mu = np.linspace(0, 1, numMu+1)
plt.subplot(1, 2, 2)
for i, r in enumerate([0, numR//4, numR//2, 3*numR//4, numR-1]):
    plt.plot(mu, E_table[r], label=f'roughness={roughness[r]:.2f}')
plt.xlabel('μ (cosθ)')
plt.ylabel('E(μ)')
plt.title('E(μ) for Different Roughnesses')
plt.legend()
plt.grid(True)

plt.tight_layout()
plt.savefig('kc_lut_plot.png')
plt.show()

print(f"E_avg range: {E_avg.min():.4f} ~ {E_avg.max():.4f}")
print(f"E_table range: {E_table.min():.4f} ~ {E_table.max():.4f}")