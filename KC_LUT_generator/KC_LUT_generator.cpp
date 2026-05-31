#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <random>
#include <chrono>

const float  PI = 3.14159265358979323846f;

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

float G_GGX(const Vector3f& wi, const Vector3f& wo, const Vector3f& N, float alpha) {
    float cosni = clamp(0.0f, 1.0f, N.dot(wi));
    float cosno = clamp(0.0f, 1.0f, N.dot(wo));
    if (cosni <= 0.0f || cosno <= 0.0f) return 0.0f;
    return G_Schlick(cosni, alpha) * G_Schlick(cosno, alpha);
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
        float r1 = get_random_float();
		float r2 = get_random_float();
        float theta_h= std::atan(alpha*std::sqrt(r1)/std::sqrt(1.0f-r1));
		float phi_h = 2.0f * PI * r2;
        Vector3f H(std::sin(theta_h) * std::cos(phi_h),
                   std::sin(theta_h) * std::sin(phi_h),
                   std::cos(theta_h));

        //Calculate wi using the reflection formula
		Vector3f wi = (H * 2.0f * wo.dot(H) - wo).normalized();
		if (wi.dot(H) <= 0.0f) continue; //Reject below hemisphere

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

int main()
{

}

