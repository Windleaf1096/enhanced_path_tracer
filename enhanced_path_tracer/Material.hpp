//
// Created by LEI XU on 5/16/19.
//
#pragma once
#ifndef RAYTRACING_MATERIAL_H
#define RAYTRACING_MATERIAL_H

#include "Vector.hpp"
#include <vector>
#include <string>
#include <cassert>
#include <fstream>

enum MaterialType { DIFFUSE,GGX};

class Material{
private:

    // Compute reflection direction
    Vector3f reflect(const Vector3f &I, const Vector3f &N) const
    {
        return I - 2 * dotProduct(I, N) * N;
    }

    // Compute refraction direction using Snell's law
    //
    // We need to handle with care the two possible situations:
    //
    //    - When the ray is inside the object
    //
    //    - When the ray is outside.
    //
    // If the ray is outside, you need to make cosi positive cosi = -N.I
    //
    // If the ray is inside, you need to invert the refractive indices and negate the normal N
    Vector3f refract(const Vector3f &I, const Vector3f &N, const float &ior) const
    {
        float cosi = clamp(-1, 1, dotProduct(I, N));
        float etai = 1, etat = ior;
        Vector3f n = N;
        if (cosi < 0) { cosi = -cosi; } else { std::swap(etai, etat); n= -N; }
        float eta = etai / etat;
        float k = 1 - eta * eta * (1 - cosi * cosi);
        return k < 0 ? 0 : eta * I + (eta * cosi - sqrtf(k)) * n;
    }

    // Compute Fresnel equation
    //
    // \param I is the incident view direction
    //
    // \param N is the normal at the intersection point
    //
    // \param ior is the material refractive index
    //
    // \param[out] kr is the amount of light reflected
    void fresnel(const Vector3f &I, const Vector3f &N, const float &ior, float &kr) const
    {
        float cosi = clamp(-1, 1, dotProduct(I, N));
        float etai = 1, etat = ior;
        if (cosi > 0) {  std::swap(etai, etat); }
        // Compute sini using Snell's law
        float sint = etai / etat * sqrtf(std::max(0.f, 1 - cosi * cosi));
        // Total internal reflection
        if (sint >= 1) {
            kr = 1;
        }
        else {
            float cost = sqrtf(std::max(0.f, 1 - sint * sint));
            cosi = fabsf(cosi);
            float Rs = ((etat * cosi) - (etai * cost)) / ((etat * cosi) + (etai * cost));
            float Rp = ((etai * cosi) - (etat * cost)) / ((etai * cosi) + (etat * cost));
            kr = (Rs * Rs + Rp * Rp) / 2;
        }
        // As a consequence of the conservation of energy, transmittance is given by:
        // kt = 1 - kr;
    }

    Vector3f toWorld(const Vector3f &a, const Vector3f &N){
        Vector3f B, C;
        if (std::fabs(N.x) > std::fabs(N.y)){
            float invLen = 1.0f / std::sqrt(N.x * N.x + N.z * N.z);
            C = Vector3f(N.z * invLen, 0.0f, -N.x *invLen);
        }
        else {
            float invLen = 1.0f / std::sqrt(N.y * N.y + N.z * N.z);
            C = Vector3f(0.0f, N.z * invLen, -N.y *invLen);
        }
        B = crossProduct(C, N);
        return a.x * B + a.y * C + a.z * N;
    }

    // Sample a halfvector according to GGX distribution
    Vector3f sampleGGX(const Vector3f& N, float alpha) {
        float r1 = get_random_float();
        float r2 = get_random_float();

        // theta of halfvector
        float theta = std::atan(alpha * std::sqrt(r1) / std::sqrt(1.0f - r1));
        float phi = 2.0f * M_PI * r2;

        float sinTheta = std::sin(theta);
        float cosTheta = std::cos(theta);

        Vector3f localH(sinTheta * std::cos(phi), sinTheta * std::sin(phi), cosTheta);
        return toWorld(localH, N);
    }

	// GGX NDF function
	float D_GGX(const Vector3f& N, const Vector3f& H, float alpha) {
		float cosThetaH = dotProduct(N, H);
		if (cosThetaH <= 0.0f) return 0.0f;
		float alpha2 = alpha * alpha;
		float denom = cosThetaH * cosThetaH * (alpha2 - 1.0f) + 1.0f;
		return alpha2 / (M_PI * denom * denom);
	}

	// GGX Fresnel function using Schlick's approximation
	Vector3f F_GGX(const Vector3f& wi, const Vector3f& h) {
		float cosTheta = std::max(0.0f, dotProduct(wi, h));  //dotProduct protect against negative values
		Vector3f F = F0 + (Vector3f(1.0f) - F0) * std::pow(1.0f - cosTheta, 5.0f);
		return F;
	}

	// GGX Geometry function using Smith's method
	float G_GGX(const Vector3f& wi, const Vector3f& wo, const Vector3f& n, float alpha) {
		float G_Smith = G_Schlick(wi, n) * G_Schlick(wo, n);
		return G_Smith;
	}

    // Calculate G_Schilick
	float G_Schlick(const Vector3f v, const Vector3f n) {
		float cosnv = dotProduct(v, n);
		if (cosnv <= 0.0f) return 0.0f;

        //formula from UE4
		//float k = alpha / 2.0f;

        //formula from Disney's principled BRDF
		float k = (alpha + 1.0f) * (alpha + 1.0f) / 8.0f;   

		return cosnv / (cosnv * (1.0f - k) + k);
    }



public:
    MaterialType m_type;
    //Vector3f m_color;
    Vector3f m_emission;
    float ior;
    Vector3f Kd, Ks;
    float specularExponent;
    //Texture tex;
	float roughness; // roughness parameter for GGX
	float alpha; // roughness parameter for GGX
	Vector3f F0; // Fresnel reflectance at normal incidence for GGX

	//Kulla-Conty compensation term parameters
    static bool kc_loaded;
    static int kc_numRoughness;
	static int kc_numMu;
	static std::vector<float> kc_E_avg;
    static std::vector<float> kc_E_table;

    //Auxiliary function for kulla-conty LUT lookup
	static void LoadKCLUT(const std::string& filename);
    static float evalE(float cosTheta, float roughenss);
	static float getEavg(float roughness);

    inline Material(MaterialType t = DIFFUSE, Vector3f e = Vector3f(0, 0, 0), float r = 0.7f);
    inline MaterialType getType();
    //inline Vector3f getColor();
    inline Vector3f getColorAt(double u, double v);
    inline Vector3f getEmission();
    inline bool hasEmission();

    // sample a ray by Material properties
    inline Vector3f sample(const Vector3f &wo, const Vector3f &N);
    // given a ray, calculate the PdF of this ray
    inline float pdf(const Vector3f &wi, const Vector3f &wo, const Vector3f &N);
    // given a ray, calculate the contribution of this ray
    inline Vector3f eval(const Vector3f &wi, const Vector3f &wo, const Vector3f &N);

};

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



Material::Material(MaterialType t, Vector3f e,float r){
    m_type = t;
    m_emission = e;
    Kd = Vector3f(0.0f);
    Ks = Vector3f(0.0f);
    ior = 1.3f;
    specularExponent = 50.0f;
    roughness = r;
    alpha = roughness * roughness;
    F0 = Vector3f(0.1f);
}

MaterialType Material::getType(){return m_type;}
///Vector3f Material::getColor(){return m_color;}
Vector3f Material::getEmission() {return m_emission;}
bool Material::hasEmission() {

    if (m_emission.norm() > EPSILON) {
        return true;
    }
    else 
        return false;
}

Vector3f Material::getColorAt(double u, double v) {
    return Vector3f();
}

//Given an incoming ray and the normal at the intersection point, sample a ray according to the material properties
Vector3f Material::sample(const Vector3f &wo, const Vector3f &N){
    switch(m_type){
        case DIFFUSE:
        {
            // uniform sample on the hemisphere
            float x_1 = get_random_float(), x_2 = get_random_float();
            float z = std::fabs(1.0f - 2.0f * x_1);
            float r = std::sqrt(1.0f - z * z), phi = 2 * M_PI * x_2;
            Vector3f localRay(r*std::cos(phi), r*std::sin(phi), z);
            return toWorld(localRay, N);
            
            break;
        }

        //GGX NDF-based importance sampling
        case GGX: {
            // Sample half-vector h according to GGX NDF
			Vector3f h = sampleGGX(N, alpha);  

            //Takes the incident direction toward the surface
			Vector3f wi = reflect(-wo, h);  

            wi = normalize(wi);

            // reject below hemisphere
            if (dotProduct(wi, N) <= 0.0f)
                return Vector3f(0.0f);

            //Returns the outgoing direction leaving the surface
            return wi;
        }

    }
}

//given a ray, calculate the pdf of this ray
float Material::pdf(const Vector3f &wi, const Vector3f &wo, const Vector3f &N){
    switch(m_type){
        case DIFFUSE:
        {
            // uniform sample probability 1 / (2 * PI)
            if (dotProduct(wi, N) > 0.0f)
                return 0.5f / M_PI;
            else
                return 0.0f;
            break;
        }

		//GGX 
        case GGX: {
			//Calculate the half-vector h
			//Handle the case when wi = -wo 
            Vector3f h_temp = wi + wo;
            if (h_temp.norm() < 1e-6f)
                return 0.0f;
			Vector3f h = normalize(h_temp);

			float D = D_GGX(N, h, alpha);
            float cosThetaH = std::max(0.0f, dotProduct(N, h));
			float cosOH = std::max(0.0f, dotProduct(wo, h));

            if (cosOH < 1e-7f) { return 0.0f;}

			//PDF for sampling wo given wi
			float pdf_wi = D * cosThetaH / (4.0f * cosOH);

			return pdf_wi;
        }

    }
}


//calculate the BRDF
Vector3f Material::eval(const Vector3f &wi, const Vector3f &wo, const Vector3f &N){
    switch(m_type){
        case DIFFUSE:
        {
            // calculate the contribution of diffuse model
            float cosalpha = dotProduct(N, wo);
            if (cosalpha > 0.0f) {
                Vector3f diffuse = Kd / M_PI;
                return diffuse;
            }
            else
                return Vector3f(0.0f);
            break;
        }

		//eval BRDF for GGX materials (Without the Kulla-Conty compensation term)
        case GGX: {
            // GGX BRDF evaluation
			Vector3f H = normalize(wi + wo);
			float cosni = std::max(0.0f, dotProduct(N, wi));
			float cosno = std::max(0.0f, dotProduct(N, wo));

			if (cosni <= 0.0f || cosno <= 0.0f) return Vector3f(0.0f);

			float D = D_GGX(N, H, alpha);
			Vector3f F = F_GGX(wi, H);
			float G = G_GGX(wi, wo, N, alpha);

			Vector3f ggx = (D * F * G) / (4.0f * cosni * cosno);

			// Apply Kulla-Conty compensation term(No color Fresnel compensation, f_add=1)
            if (roughness > 0.0f && kc_loaded) {
                float E_o = evalE(cosno, roughness);
                float E_i = evalE(cosni, roughness);
				float E_avg = getEavg(roughness);

				float denominator = 1.0f - E_avg;
				if (denominator > 1e-6f) {
                    float f_ms = (1.0f - E_o) * (1.0f - E_i) / (M_PI * denominator);
                    ggx += Vector3f(f_ms);
				}
            }
			return ggx;

        }
    }
}

#endif //RAYTRACING_MATERIAL_H
