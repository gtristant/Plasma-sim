#ifndef VEC3_H
#define VEC3_H

#include <ostream>

template <typename T>
struct vec3 {
    vec3(const T u, const T v, const T w);
    vec3(const T s);
    vec3(const T a[3]);
    vec3();

    T& operator[](int i);
    const T& operator[](int i) const;
    T operator()(int i) const;
    vec3<T>& operator=(double s);
    vec3<T>& operator+=(const vec3<T>& o);
    vec3<T>& operator-=(const vec3<T>& o);

protected:
    T d[3];
};

template<typename T>
vec3<T> operator+(const vec3<T>& a, const vec3<T>& b);

template<typename T>
vec3<T> operator-(const vec3<T>& a, const vec3<T>& b);

template<typename T>
vec3<T> operator*(const vec3<T>& a, const vec3<T>& b);

template<typename T>
vec3<T> operator/(const vec3<T>& a, const vec3<T>& b);

template<typename T>
vec3<T> operator*(const vec3<T> &a, T s);

template<typename T>
vec3<T> operator*(T s, const vec3<T> &a);

template<typename T>
std::ostream& operator<<(std::ostream &out, const vec3<T>& v);

template<typename T>
vec3<T>& operator*=(vec3<T>& a, double s);

template<typename T>
vec3<T>& operator/=(vec3<T>& a, const vec3<T>& b);

template<typename T>
bool operator!=(const vec3<T>& a, int s);

template<typename T>
bool operator!=(int s, const vec3<T>& a);

using double3 = vec3<double>;
using int3 = vec3<int>;

#endif