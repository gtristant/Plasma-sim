#include "field.h"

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
vec3<T>& vec3<T>::operator+=(vec3<T> o) {
    d[0] += o[0];
    d[1] += o[1];
    d[2] += o[2];
    return *this;
}

template<typename T>
vec3<T>& vec3<T>::operator-=(vec3<T> o) {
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
std::ostream& operator<<(std::ostream &out, vec3<T>& v) {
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

template <typename T>
Field_<T>::Field_(int ni, int nj, int nk) :
    ni{ni}, nj{nj}, nk{nk} {
    data = new T**[ni];
    for (int i = 0; i < ni; i++) {
        data[i] = new T*[nj];
        for (int j = 0; j < nj; j++) {
            data[i][j] = new T[nk];
        }
    }
}

template <typename T>
Field_<T>::Field_(const Field_ &other) :
    Field_{other.ni, other.nj, other.nk} {
    for (int i = 0; i < ni; i++) {
        for (int j = 0; j < nj; j++) {
            for (int k = 0; k < nk; k++) {
                data[i][j][k] = other(i, j, k);
            }
        }
    }
}

template <typename T>
Field_<T>::Field_(Field_ &&other) :
    ni{other.ni}, nj{other.nj}, nk{other.nk} {
    data = other.data;
    other.data = nullptr;
}

template <typename T>
Field_<T>& Field_<T>::operator=(Field_ &&f) {
    if (this != &f) {
        ni = f.ni;
        nj = f.nj;
        nk = f.nk;
        data = f.data;
        f.data = nullptr;
    }
    return *this;
}

template <typename T>
Field_<T>::~Field_() {
    if (data == nullptr) {
        return;
    }

    for (int i = 0; i < ni; i++) {
        for (int j = 0; j < nj; j++) {
            delete[] data[i][j];
        }

        delete[] data[i];
    }

    delete[] data;
}

template <typename T>
T** Field_<T>::operator[](int i) {
    return data[i];
}

template <typename T>
T Field_<T>::operator()(int i, int j, int k) const {
    return data[i][j][k];
}

template <typename T>
void Field_<T>::operator=(double s) {
    for (int i = 0; i < ni; i++) {
        for (int j = 0; j < nj; j++) {
            for (int k = 0; k < nk; k++) {
                data[i][j][k] = s;
            }
        }
    }
}

template <typename T>
void Field_<T>::operator/=(const Field_ &other) {
    for (int i = 0; i < ni; i++) {
        for (int j = 0; j < nj; j++) {
            for (int k = 0; k < nk; k++) {
                if (other.data[i][j][k] != 0) {
                    data[i][j][k] /= other.data[i][j][k];
                } else {
                    data[i][j][k] = 0;
                }
            }
        }
    }
}

template <typename T>
Field_<T>& Field_<T>::operator+=(const Field_ &other) {
    for (int i = 0; i < ni; i++) {
        for (int j = 0; j < nj; j++) {
            for (int k = 0; k < nk; k++) {
                data[i][j][k] += other(i, j, k);
            }
        }
    }
    return *this;
}

template <typename T>
Field_<T>& Field_<T>::operator*=(double s) {
    for (int i = 0; i < ni; i++) {
        for (int j = 0; j < nj; j++) {
            for (int k = 0; k < nk; k++) {
                data[i][j][k] *= s;
            }
        }
    }
    return *this;
}

template<typename T>
Field_<T> operator*(double s, const Field_<T>& f) {
    Field_<T> r(f);
    return r *= s;
}

template<typename T>
std::ostream& operator<<(std::ostream &out, Field_<T> &f) {
    for (int k = 0; k < f.nk; k++, out << "\n") {
        for (int j = 0; j < f.nj; j++) {
            for (int i = 0; i < f.ni; i++) {
                out << f.data[i][j][k] << " ";
            }
        }
    }
    return out;
}

template struct vec3<double>;
template struct vec3<int>;

template class Field_<double>;
template class Field_<double3>;

template std::ostream& operator<<(std::ostream &out, vec3<double>& v);
template std::ostream& operator<<(std::ostream &out, vec3<int>& v);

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

template std::ostream& operator<<(std::ostream &out, Field_<double> &f);
template std::ostream& operator<<(std::ostream &out, Field_<double3> &f);

template Field_<double> operator*(double s, const Field_<double>& f);
template Field_<double3> operator*(double s, const Field_<double3>& f);
