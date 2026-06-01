//
// Created by LEI XU on 5/16/19.
//
//#pragma once
#ifndef RAYTRACING_MATERIAL_H
#define RAYTRACING_MATERIAL_H

#include "Vector.hpp"
#include "Global.hpp"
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

    Vector3f toWorld(const Vector3f &a, const Vector3f &N)const {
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
	float D_GGX(const Vector3f& N, const Vector3f& H, float alpha)const {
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
		//Smith's method with Schlick's approximation for G1
        //float G_Smith = G_Schlick(wi, n) * G_Schlick(wo, n);

		//Smith's method with exact G1 for GGX
		float G_Smith = G_Exact(wi, n, alpha) * G_Exact(wo, n, alpha);
		return G_Smith;
	}

    // Calculate G_Schlick
	float G_Schlick(const Vector3f v, const Vector3f n) {
		float cosnv = dotProduct(v, n);
		if (cosnv <= 0.0f) return 0.0f;

        //formula from UE4
		//float k = alpha / 2.0f;

        //formula from Disney's principled BRDF
		float k = (alpha + 1.0f) * (alpha + 1.0f) / 8.0f;   

		return cosnv / (cosnv * (1.0f - k) + k);
    }

	//VNDF helper functions
    Vector3f toLocal(const Vector3f& v, const Vector3f& N)const {
        //Similar to toWorld()
		Vector3f B, C;
		if (std::fabs(N.x) > std::fabs(N.y)) {
			float invLen = 1.0f / std::sqrt(N.x * N.x + N.z * N.z);
			C = Vector3f(N.z * invLen, 0.0f, -N.x * invLen);
		}
		else {
			float invLen = 1.0f / std::sqrt(N.y * N.y + N.z * N.z);
			C = Vector3f(0.0f, N.z * invLen, -N.y * invLen);
		}
		B = crossProduct(C, N);
		return Vector3f(dotProduct(v, B), dotProduct(v, C), dotProduct(v, N));
    }

	//Exact Smith G function (isotropic GGX, single direction)
    float G_Exact(const Vector3f& v, const Vector3f& N, float alpha) const {
		float cosTheta = dotProduct(v, N);
		if (cosTheta <= 0.0f) return 0.0f;
		float tanThea2 = (1.0f - cosTheta * cosTheta) / (cosTheta * cosTheta);
		float root = std::sqrt(1.0f + alpha * alpha * tanThea2);
		return 2.0f / (1.0f + root);
    }

	//VNDF sampling: Sample wi by given wo and N
    Vector3f sampleVNDF(const Vector3f& wo, const Vector3f& N) const {
		//Transform wo to local space
		Vector3f wo_local = toLocal(wo, N);

		if (wo_local.z <= 0.0f) return Vector3f(0.0f);

        //Construct the stretched view direction
		Vector3f v_stretch = Vector3f(alpha * wo_local.x, alpha * wo_local.y, wo_local.z).normalized();

		float u1 = get_random_float();
		float u2 = get_random_float();

        //Sample point P on the unit disk
        float r = std::sqrt(u1);
		float phi = 2.0f * M_PI * u2;
		float p_x = r * std::cos(phi);
		float p_y = r * std::sin(phi);

		//Calculate the normal of the hemisphere
        //h_stretch = (p_x, p_y, (p_x * v_stretch.x + p_y * v_stretch.y) / v_stretch.z)
		float t = (p_x * v_stretch.x + p_y * v_stretch.y) / v_stretch.z;
		Vector3f h_stretch = Vector3f(p_x, p_y, t).normalized();

		//Transform h_stretch back to the original hemisphere
		Vector3f h = Vector3f(alpha * h_stretch.x, alpha * h_stretch.y, std::max(0.0f, h_stretch.z)).normalized();
		Vector3f wi_local = reflect(-wo_local, h);

		if (wi_local.z <= 0.0f) return Vector3f(0.0f);

		return toWorld(wi_local, N);
    }

	//pdf for VNDF sampling
    float pdfVNDF(const Vector3f& wi, const Vector3f& wo, const Vector3f& N) const {
		//Calculate the half-vector h
		Vector3f h = wi + wo;
		float cosThetaH = dotProduct(N, h);
		if (cosThetaH <= 0.0f) return 0.0f;

		float D = D_GGX(N, h, alpha);

		float G1 = G_Exact(wo, N, alpha);

		float denom = 4.0f * std::abs(dotProduct(wo, N));
		if (denom < 1e-6f) return 0.0f;
        return D * G1 / denom;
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
	Vector3f F_avg;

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


    inline Material(MaterialType t = GGX, Vector3f f0 = Vector3f(0, 0, 0), float r = 0.7f,Vector3f kd = Vector3f(0, 0, 0));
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


Material::Material(MaterialType t, Vector3f f0,float r,Vector3f kd){
    m_type = t;
    m_emission = Vector3f(0.0f);
    Kd = kd;
    Ks = Vector3f(0.0f);
    ior = 1.3f;
    specularExponent = 50.0f;
    roughness = r;
    alpha = roughness * roughness;
    F0 = f0;

	//Precompute Kulla-Conty compensation term F_avg
	F_avg = F0 + (Vector3f(1.0f) - F0) *(1.0f/21.0f) ;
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
//Implement mixed sampling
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

            float prob_ggx = 0.5f;

            if (get_random_float() < prob_ggx) {
                //Original sampling

                // Sample half-vector h according to GGX NDF
                //Vector3f h = sampleGGX(N, alpha);

                ////Takes the incident direction toward the surface
                //Vector3f wi = reflect(-wo, h);

                //wi = normalize(wi);

                //// reject below hemisphere
                //if (dotProduct(wi, N) <= 0.0f)
                //    return Vector3f(0.0f);

                //Returns the outgoing direction leaving the surface
                return sampleVNDF(wo, N);
            }
            else {
				//Cosine weighted hemisphere sampling 
				float r1 = get_random_float(), r2 = get_random_float();
				float z = std::sqrt(1.0f - r1);

                float r = std::sqrt(1.0f - z * z);
				float phi = 2.0f * M_PI * r2;
				Vector3f localRay(r * std::cos(phi), r * std::sin(phi), z);
				return toWorld(localRay, N);
            }


        }

    }
}

//given a ray, calculate the pdf of this ray
//Implement mixed sampling pdf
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

        case GGX: {
			//Calculate the half-vector h
			//Handle the case when wi = -wo 
   //         Vector3f h_temp = wi + wo;
   //         if (h_temp.norm() < 1e-6f)
   //             return 0.0f;
			//Vector3f h = normalize(h_temp);

			//float D = D_GGX(N, h, alpha);
   //         float cosThetaH = std::max(0.0f, dotProduct(N, h));
			//float cosOH = std::max(0.0f, dotProduct(wo, h));

   //         if (cosOH < 1e-7f) { return 0.0f;}

			////PDF for sampling wo given wi
			//float pdf_wi = D * cosThetaH / (4.0f * cosOH);

			float pdf_wi = pdfVNDF(wi, wo, N);


			//Mixed sampling PDF
            float pdf_cos = dotProduct(wi, N) / M_PI;
			float prob_ggx = 0.5f;
			return prob_ggx * pdf_wi + (1.0f - prob_ggx) * pdf_cos;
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

			// Apply Kulla-Conty compensation term
            if (roughness > 0.0f && kc_loaded) {
                float E_o = evalE(cosno, roughness);
                float E_i = evalE(cosni, roughness);
				float E_avg = getEavg(roughness);

				float denominator = 1.0f - E_avg;
				if (denominator > 1e-6f) {
                    float f_ms_scalar = (1.0f - E_o) * (1.0f - E_i) / (M_PI * denominator);
					
                    Vector3f nume = F_avg * E_avg;
					Vector3f denom = Vector3f(1.0f) - F_avg * (Vector3f(1.0f) - E_avg);
                    Vector3f f_add;
					f_add.x = nume.x / denom.x;
					f_add.y = nume.y / denom.y;
					f_add.z = nume.z / denom.z;

					//Add the compensation term to the original GGX BRDF
                    Vector3f f_comp = f_add * f_ms_scalar;
					ggx += f_comp;
				}
            }
			return ggx;

        }
    }
}

#endif //RAYTRACING_MATERIAL_H
