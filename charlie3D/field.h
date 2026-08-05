#ifndef _FIELD_H
#define _FIELD_H

#include <ostream>

#include "vec3.h"

template<typename T> class Field_;

template<typename T>
Field_<T> operator*(double s, const Field_<T>& f);

template <typename T>
class Field_ {
    public:
        Field_(int ni, int nj, int nk);
        Field_(const Field_ &other);
        Field_(Field_ &&other);
        Field_& operator=(Field_ &&f);
        ~Field_();

        T** operator[](int i) {return data[i];}
        T operator()(int i, int j, int k) const {return data[i][j][k];}

        void operator=(double s);
        void operator/=(const Field_ &other);

        Field_& operator+=(const Field_ &other);
        Field_& operator*=(double s);

        friend Field_<T> operator*<>(double s, const Field_<T>& f);

        template<typename S>
        friend std::ostream& operator<<(std::ostream &out, const Field_<S>& f);

        void scatter(double3 lc, double value);
        T gather(double3 lc);

    protected:
        int ni, nj, nk;
        T ***data;
};

template<typename T>
std::ostream& operator<<(std::ostream &out, const Field_<T>& f);

using Field = Field_<double>;
using Field3 = Field_<double3>;

#endif
