#include "vec3.h"

template <typename T>
vec3<T>::vec3(const T u, const T v, const T w) : d{u, v, w} {}

template <typename T>
vec3<T>::vec3(const T s) : d{s, s, s} {}

template <typename T>
vec3<T>::vec3(const T a[3]) : d{a[0], a[1], a[2]} {}

template <typename T>
vec3<T>::vec3() : d{0, 0, 0} {}

template<typename T>
T& vec3<T>::operator[](int i) {
    return d[i];
}

template<typename T>
const T& vec3<T>::operator[](int i) const {
    return d[i];
}

template<typename T>
T vec3<T>::operator()(int i) const {
    return d[i];
}

template<typename T>
vec3<T>& vec3<T>::operator=(double s) {
    d[0] = s;
    d[1] = s;
    d[2] = s;
    return *this;
}

template<typename T>
vec3<T>& vec3<T>::operator+=(const vec3<T>& o) {
    d[0] += o[0];
    d[1] += o[1];
    d[2] += o[2];
    return *this;
}

template<typename T>
vec3<T>& vec3<T>::operator-=(const vec3<T>& o) {
    d[0] -= o[0];
    d[1] -= o[1];
    d[2] -= o[2];
    return *this;
}

template<typename T>
vec3<T> operator+(const vec3<T>& a, const vec3<T>& b) {
    return vec3<T>(a(0) + b(0), a(1) + b(1), a(2) + b(2));
}

template<typename T>
vec3<T> operator-(const vec3<T>& a, const vec3<T>& b) {
    return vec3<T>(a(0) - b(0), a(1) - b(1), a(2) - b(2));
}

template<typename T>
vec3<T> operator*(const vec3<T>& a, const vec3<T>& b) {
    return vec3<T>(a(0) * b(0), a(1) * b(1), a(2) * b(2));
}

template<typename T>
vec3<T> operator/(const vec3<T>& a, const vec3<T>& b) {
    return vec3<T>(a(0) / b(0), a(1) / b(1), a(2) / b(2));
}

template<typename T>
vec3<T> operator*(const vec3<T> &a, T s) {
    return vec3<T>(a(0) * s, a(1) * s, a(2) * s);
}

template<typename T>
vec3<T> operator*(T s, const vec3<T> &a) {
    return vec3<T>(a(0) * s, a(1) * s, a(2) * s);
}

template<typename T>
std::ostream& operator<<(std::ostream &out, const vec3<T>& v) {
    out << v[0] << " " << v[1] << " " << v[2];
    return out;
}

template<typename T>
vec3<T>& operator*=(vec3<T>& a, double s) {
    a[0] *= s;
    a[1] *= s;
    a[2] *= s;
    return a;
}

template<typename T>
vec3<T>& operator/=(vec3<T>& a, const vec3<T>& b) {
    a[0] /= b(0);
    a[1] /= b(1);
    a[2] /= b(2);
    return a;
}

template<typename T>
bool operator!=(const vec3<T>& a, int s) {
    return a(0) != s || a(1) != s || a(2) != s;
}

template<typename T>
bool operator!=(int s, const vec3<T>& a) {
    return a != s;
}

template struct vec3<double>;
template struct vec3<int>;

template std::ostream& operator<<(std::ostream &out, const vec3<double>& v);
template std::ostream& operator<<(std::ostream &out, const vec3<int>& v);

template vec3<double> operator+(const vec3<double>& a, const vec3<double>& b);
template vec3<double> operator-(const vec3<double>& a, const vec3<double>& b);
template vec3<double> operator*(const vec3<double>& a, const vec3<double>& b);
template vec3<double> operator/(const vec3<double>& a, const vec3<double>& b);
template vec3<double> operator*(const vec3<double> &a, double s);
template vec3<double> operator*(double s, const vec3<double> &a);
template vec3<double>& operator*=(vec3<double>& a, double s);
template vec3<double>& operator/=(vec3<double>& a, const vec3<double>& b);
template bool operator!=(const vec3<double>& a, int s);
template bool operator!=(int s, const vec3<double>& a);

template vec3<int> operator+(const vec3<int>& a, const vec3<int>& b);
template vec3<int> operator-(const vec3<int>& a, const vec3<int>& b);
template vec3<int> operator*(const vec3<int>& a, const vec3<int>& b);
template vec3<int> operator/(const vec3<int>& a, const vec3<int>& b);
template vec3<int> operator*(const vec3<int> &a, int s);
template vec3<int> operator*(int s, const vec3<int> &a);