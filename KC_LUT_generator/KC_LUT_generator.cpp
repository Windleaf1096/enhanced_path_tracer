#ifdef _OPENMP
#include <omp.h>
#endif

#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <random>
#include <chrono>

const float  PI = 3.1415926535897f;

// Get the nth value of the Halton sequence with the given base.
float halton(int n, int base) {
    float f = 1.0f, r = 0.0f;
    while (n > 0) {
        f = f / base;
        r += f * (n % base);
        n /= base;
    }
    return r;
}

struct Vector3f {
    float x, y, z;
    Vector3f() : x(0), y(0), z(0) {}
    Vector3f(float v) : x(v), y(v), z(v) {}
    Vector3f(float a, float b, float c) : x(a), y(b), z(c) {}
    Vector3f operator*(float s) const { return Vector3f(x * s, y * s, z * s); }
    Vector3f operator+(const Vector3f& v) const { return Vector3f(x + v.x, y + v.y, z + v.z); }
    Vector3f operator-(const Vector3f& v) const { return Vector3f(x - v.x, y - v.y, z - v.z); }
    float dot(const Vector3f& v) const { return x * v.x + y * v.y + z * v.z; }
    Vector3f normalized() const {
        float n = std::sqrt(x * x + y * y + z * z);
        return Vector3f(x / n, y / n, z / n);
    }
};

float get_random_float() {
    static thread_local std::mt19937 gen(std::random_device{}());
    static thread_local std::uniform_real_distribution<float> dis(0.0f, 1.0f);
    return dis(gen);
}

float clamp(float lo, float hi, float v) {
    return std::max(lo, std::min(hi, v));
}

//GGX core functions
float D_GGX(const Vector3f& N, const Vector3f& H, float alpha) {
    float cosThetaH = clamp(0.0f, 1.0f, N.dot(H));
	if (cosThetaH <= 0.0f) return 0.0f;
    float alpha2 = alpha * alpha;
    float denom = cosThetaH * cosThetaH * (alpha2 - 1.0f) + 1.0f;
    return alpha2 / (PI * denom * denom);
}

Vector3f F_GGX(const Vector3f& wi, const Vector3f& h, const Vector3f& F0) {
    float cosTheta = clamp(0.0f, 1.0f, wi.dot(h));
    return F0 + (Vector3f(1.0f) - F0) * std::pow(1.0f - cosTheta, 5.0f);
}

float G_Schlick(float cosTheta, float alpha) {
	float k = (alpha + 1.0f) * (alpha + 1.0f) / 8.0f;   // Disney formula
    return cosTheta / (cosTheta * (1.0f - k) + k);
}



//Exact Smith G function (isotropic GGX, single direction)
float G_Exact(const Vector3f& v, const Vector3f& N, float alpha){
    float cosTheta = v.dot(N);
    if (cosTheta <= 0.0f) return 0.0f;
    float tanThea2 = (1.0f - cosTheta * cosTheta) / (cosTheta * cosTheta);
    float root = std::sqrt(1.0f + alpha * alpha * tanThea2);
    return 2.0f / (1.0f + root);
}

float G_GGX(const Vector3f& wi, const Vector3f& wo, const Vector3f& N, float alpha) {
    float cosni = clamp(0.0f, 1.0f, N.dot(wi));
    float cosno = clamp(0.0f, 1.0f, N.dot(wo));
    if (cosni <= 0.0f || cosno <= 0.0f) return 0.0f;
    return G_Schlick(cosni, alpha) * G_Schlick(cosno, alpha);
    //return G_Exact(wi, N, alpha) * G_Exact(wo, N, alpha);
}

//Evaluate GGX BRDF(single channel,F0=1.0f)
float ggx_brdf(const Vector3f& wi, const Vector3f& wo, const Vector3f& N, float alpha) {
    Vector3f H = (wi + wo).normalized();
    float cosni = clamp(0.0f, 1.0f, N.dot(wi));
    float cosno = clamp(0.0f, 1.0f, N.dot(wo));
    if (cosni <= 0.0f || cosno <= 0.0f) return 0.0f;

    float D = D_GGX(N, H, alpha);
    Vector3f F = F_GGX(wi, H, Vector3f(1.0f));  // F0=1
    float G = G_GGX(wi, wo, N, alpha);

    return (D * F.x * G) / (4.0f * cosni * cosno);
}

//Compute E(μ_o) = ∫_hemi f_r * μ_i dω_i
float integrateE(float cosTheta_o, float alpha, int numSamples) {
	Vector3f N(0.0f, 0.0f, 1.0f);
	float sinTheta_o = std::sqrt(1.0f - cosTheta_o * cosTheta_o);
	Vector3f wo(sinTheta_o, 0.0f, cosTheta_o); //Azimuth φ

	float sum = 0.0f;

    for (int s = 0; s < numSamples; s++) {
        //Sample incident direction wi using GGX importance sampling 
        // (based on microfacet distribution)

        //float r1 = get_random_float();
		//float r2 = get_random_float();

		//Use Halton sequence for better convergence
		float r1 = halton(s, 2);
		float r2 = halton(s, 3);

        float theta_h= std::atan(alpha*std::sqrt(r1)/std::sqrt(1.0f-r1));
		float phi_h = 2.0f * PI * r2;
        Vector3f H(std::sin(theta_h) * std::cos(phi_h),
                   std::sin(theta_h) * std::sin(phi_h),
                   std::cos(theta_h));

        //Calculate wi using the reflection formula
		Vector3f wi = (H * 2.0f * wo.dot(H) - wo).normalized();
		if (wi.dot(N) <= 0.0f) continue; //Reject below hemisphere

		//Compute the PDF of sampling wi 
		float D = D_GGX(N, H, alpha);
        float pdf = D * std::abs(H.dot(N)) / (4.0f * std::abs(wo.dot(H)));
		if (pdf < 1e-6f) continue; //Avoid numerical issues

		//Evaluate the BRDF for this pair of directions
		float brdf = ggx_brdf(wi, wo, N, alpha);
        float cosTheta_i = std::abs(wi.dot(N));
		sum += brdf * cosTheta_i / pdf;   
    }

	return sum / numSamples;
}

//main function to generate LUT
int main()
{
	//Parameters
    const int numRoughness = 64; //Number of roughness samples (including 0 and 1).
    const int numMu = 128;   //Number of μ intervals (actual number of points is numMu + 1).
    const int integrationSamples = std::pow(2, 16);  //Number of integral samples per (roughness, μ).

    //Prompt message
    std::cout << "Generating Kulla-Conty LUT..." << std::endl;
    std::cout << "Roughness points: " << numRoughness << std::endl;
    std::cout << "Mu points: " << numMu << std::endl;
    std::cout << "Integration samples per cell: " << integrationSamples << std::endl;
    auto start_time = std::chrono::steady_clock::now();

	//Storage for LUT values
    std::vector<float> E_avg(numRoughness);
	std::vector<std::vector<float>> E_table(numRoughness, std::vector<float>(numMu + 1));

#pragma omp parallel for

    for (int ir = 0; ir < numRoughness; ir++) {
        float roughness = ir / (float)(numRoughness - 1);
        float alpha = roughness * roughness;
        std::cout << "Processing roughness " << roughness << " (" << ir + 1 << "/" << numRoughness << ")" << std::endl;

        //Compute E(mu) table
        for (int imu = 0; imu <= numMu; imu++) {
            float mu = imu / (float)numMu;
            float E_mu = integrateE(mu, alpha, integrationSamples);
            E_table[ir][imu] = E_mu;
            //if (imu % 16 == 0) std::cout << "  mu = " << mu << ", E(μ) = " << E_mu << std::endl;
        }

        //Compute E_avg = 2 * ∫_0^1 E(mu) * mu dmu 
        //(using the trapezoidal rule)
        float sum = 0.0f;
        for (int imu = 0; imu < numMu; imu++) {
            float muL = imu / (float)numMu;
            float muR = (imu + 1) / (float)numMu;
            float valL = E_table[ir][imu] * muL;
            float valR = E_table[ir][imu + 1] * muR;
            sum += (valL + valR) * (muR - muL) * 0.5f; //Trapezoidal area
        }
        E_avg[ir] = 2.0f * sum;
        //std::cout << "  E_avg = " << E_avg[ir] << std::endl;
    }

        //Write into the binary file
        std::string filename = "../Data/kc_lut.bin";
        std::ofstream fout(filename, std::ios::binary);
        if (!fout) {
			std::cerr << "Error opening file for writing: " << filename << std::endl;
			return 1;
        }
		fout.write(reinterpret_cast<const char*>(&numRoughness), sizeof(int));
		fout.write(reinterpret_cast<const char*>(&numMu), sizeof(int));
		fout.write(reinterpret_cast<const char*>(E_avg.data()), E_avg.size() * sizeof(float));

        for (int ir = 0; ir < numRoughness; ir++) {
            fout.write(reinterpret_cast<const char*>(E_table[ir].data()),
                E_table[ir].size() * sizeof(float));
        }
        fout.close();

        //Completion message
		auto end_time = std::chrono::steady_clock::now();
		double elapsed = std::chrono::duration<double>(end_time - start_time).count();
        std::cout << "LUT generated successfully: " << filename << std::endl;
        std::cout << "Time taken: " << elapsed << " seconds" << std::endl;
}

