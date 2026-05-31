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

}

int main()
{

}

