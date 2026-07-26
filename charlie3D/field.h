#ifndef _FIELD_H
#define _FIELD_H

#include <ostream>

template<typename T> class Field_;

template<typename T>
Field_<T> operator*(double s, const Field_<T>& f);

template <typename T>
struct vec3 {
    vec3(const T u, const T v, const T w);
    vec3(const T s);
    vec3(const T a[3]);
    vec3();

    T& operator[](int i);
    T operator()(int i) const;
    vec3<T>& operator=(double s);
    vec3<T>& operator+=(vec3<T> o);
    vec3<T>& operator-=(vec3<T> o);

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
std::ostream& operator<<(std::ostream &out, vec3<T>& v);

template<typename T>
vec3<T>& operator*=(vec3<T>& a, double s);

template<typename T>
vec3<T>& operator/=(vec3<T>& a, const vec3<T>& b);

using double3 = vec3<double>;
using int3 = vec3<int>;

template <typename T>
class Field_
{
public:
    Field_(int ni, int nj, int nk);
    Field_(const Field_ &other);
    Field_(Field_ &&other);
    Field_& operator=(Field_ &&f);
    ~Field_();

    T** operator[](int i);
    T operator()(int i, int j, int k) const;

    void operator=(double s);
    void operator/=(const Field_ &other);

    Field_& operator+=(const Field_ &other);
    Field_& operator*=(double s);

    friend Field_<T> operator*<>(double s, const Field_<T>& f);

    template<typename S>
    friend std::ostream& operator<<(std::ostream &out, Field_<S> &f);

protected:
    int ni, nj, nk;
    T ***data;
};

template<typename T>
std::ostream& operator<<(std::ostream &out, Field_<T> &f);

using Field = Field_<double>;
using Field3 = Field_<double3>;

#endif
