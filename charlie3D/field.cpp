#include "field.h"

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
std::ostream& operator<<(std::ostream &out, const Field_<T>& f) {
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

template std::ostream& operator<<(std::ostream &out, const Field_<double>& f);
template std::ostream& operator<<(std::ostream &out, const Field_<double3>& f);

template Field_<double> operator*(double s, const Field_<double>& f);
template Field_<double3> operator*(double s, const Field_<double3>& f);


template <typename T>
void Field_<T>::scatter(double3 lc, double value) {
    if(lc[0] < 0 || lc[0] >= ni-1 || lc[1] < 0 || lc[1] >= nj-1 || lc[2] < 0 || lc[2] >= nk-1) return;

    int i = (int) lc[0]; double di = lc[0] - i;
    int j = (int) lc[1]; double dj = lc[1] - j;
    int k = (int) lc[2]; double dk = lc[2] - k;

    data[i][j][k] += value * (1 - di) * (1 - dj) * (1 - dk);
    data[i+1][j][k] += value * di * (1 - dj) * (1 - dk);
    data[i+1][j+1][k] += value * di * dj * (1 - dk);
    data[i][j+1][k] += value * (1 - di) * dj * (1 - dk);
    data[i][j][k+1] += value * (1 - di) * (1 - dj) * dk;
    data[i+1][j][k+1] += value * di * (1 - dj) * dk;
    data[i+1][j+1][k+1] += value * di * dj * dk;
    data[i][j+1][k+1] += value * (1 - di) * dj * dk;
}

template <typename T>
T Field_<T>::gather(double3 lc) {
    int i = (int) lc[0]; double di = lc[0] - i;
    int j = (int) lc[1]; double dj = lc[1] - j;
    int k = (int) lc[2]; double dk = lc[2] - k;
    
    return data[i][j][k] * (1 - di) * (1 - dj) * (1 - dk) +
           data[i+1][j][k] * di * (1 - dj) * (1 - dk) +
           data[i+1][j+1][k] * di * dj * (1 - dk) +
           data[i][j+1][k] * (1 - di) * dj * (1 - dk) +
           data[i][j][k+1] * (1 - di) * (1 - dj) * dk +
           data[i+1][j][k+1] * di * (1 - dj) * dk +
           data[i+1][j+1][k+1] * di * dj * dk +
           data[i][j+1][k+1] * (1 - di) * dj * dk;
}