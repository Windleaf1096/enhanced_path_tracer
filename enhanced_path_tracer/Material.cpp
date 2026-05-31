//Move Kulla-Conty energy compensation methods from Material.hpp to Material.cpp
#include "Material.hpp"
#include <fstream>
#include <iostream>
#include <algorithm>  

//Static data member initialization
bool Material::kc_loaded = false;
int Material::kc_numRoughness = 0;
int Material::kc_numMu = 0;
std::vector<float> Material::kc_E_avg;
std::vector<float> Material::kc_E_table;

void Material::LoadKCLUT(const std::string& filename) {
	std::ifstream fin(filename, std::ios::binary);
	if (!fin) {
		std::cerr << "Warning: Cannot open KC LUT file: " << filename
			<< ". Kulla-Conty compensation disabled." << std::endl;
		std::cerr << "Manually run KC_LUT_generator.cpp in the KC_LUT_generator project folder to generate kc_lut.bin." << std::endl;
		return;
	}

	fin.read(reinterpret_cast<char*>(&kc_numRoughness), sizeof(int));
	fin.read(reinterpret_cast<char*>(&kc_numMu), sizeof(int));

	int eAvgSize = kc_numRoughness;
	kc_E_avg.resize(eAvgSize);
	fin.read(reinterpret_cast<char*>(kc_E_avg.data()), eAvgSize * sizeof(float));

	int tableSize = kc_numRoughness * (kc_numMu + 1);
	kc_E_table.resize(tableSize);
	fin.read(reinterpret_cast<char*>(kc_E_table.data()), tableSize * sizeof(float));

	fin.close();
	kc_loaded = true;
	std::cout << "Loaded KC LUT: roughness points=" << kc_numRoughness
		<< ", mu points=" << kc_numMu << std::endl;
}

float Material::evalE(float cosTheta, float roughness) {
	if (!kc_loaded) return 0.0f; //No compensation
	float mu = std::clamp(cosTheta, 0.0f, 1.0f);
	float r = std::clamp(roughness, 0.0f, 1.0f);

	//Roughness index (float)
	float rIdx = r * (kc_numRoughness - 1);
	int ir0 = static_cast<int>(rIdx);
	int ir1 = std::min(ir0 + 1, kc_numRoughness - 1);
	float t_r = rIdx - ir0;

	//Mu index (float)
	float muIdx = mu * kc_numMu;
	int imu0 = static_cast<int>(muIdx);
	int imu1 = std::min(imu0 + 1, kc_numMu);
	float t_mu = muIdx - imu0;

	//Row-major access helper lambda
	auto get = [&](int ir, int imu) -> float {
		return kc_E_table[ir * (kc_numMu + 1) + imu];
		};

	//Bilinear interpolation
	float v00 = get(ir0, imu0);
	float v10 = get(ir1, imu0);
	float v01 = get(ir0, imu1);
	float v11 = get(ir1, imu1);

	float v0 = v00 * (1.0f - t_mu) + v01 * t_mu;
	float v1 = v10 * (1.0f - t_mu) + v11 * t_mu;
	return v0 * (1.0f - t_r) + v1 * t_r;
}

float Material::getEavg(float roughness) {
	if (!kc_loaded) return 0.0f; //No compensation
	float r = std::clamp(roughness, 0.0f, 1.0f);
	float rIdx = r * (kc_numRoughness - 1);
	int ir0 = static_cast<int>(rIdx);
	int ir1 = std::min(ir0 + 1, kc_numRoughness - 1);
	float t = rIdx - ir0;
	return kc_E_avg[ir0] * (1.0f - t) + kc_E_avg[ir1] * t;
}

