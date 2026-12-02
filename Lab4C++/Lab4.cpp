#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <utility>
using namespace std;

const int N = 3;   // размерность задачи (по методичке x из R^3)

typedef vector<vector<double> > Matrix;

// =====================
// Класс Point (твой, print под 3 координаты)
// =====================
class Point {
private:
    vector<double> coords;

public:
    Point() {}
    Point(vector<double> c) : coords(c) {}

    Point operator+(const Point& p) const {
        Point res;
        for (int i = 0; i < (int)coords.size(); i++)
            res.coords.push_back(coords[i] + p.coords[i]);
        return res;
    }

    Point operator*(double s) const {
        Point res;
        for (int i = 0; i < (int)coords.size(); i++)
            res.coords.push_back(coords[i] * s);
        return res;
    }

    double norma() const {
        double sum = 0;
        for (int i = 0; i < (int)coords.size(); i++)
            sum += coords[i] * coords[i];
        return sqrt(sum);
    }

    double get(int i) const { return coords[i]; }

    void print() const {
        cout << fixed << setprecision(4) << "(";
        for (int i = 0; i < (int)coords.size(); i++) {
            cout << coords[i];
            if (i < (int)coords.size() - 1) cout << ", ";
        }
        cout << ")";
    }
};

// =====================
// Задание 4: скалярное произведение и матрица * точка (через указатели)
// =====================
double dot(const Point* a, const Point* b) {
    double s = 0;
    for (int i = 0; i < N; i++)
        s += a->get(i) * b->get(i);
    return s;
}

Point mul(const Matrix* A, const Point* x) {
    vector<double> res(N, 0);
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            res[i] += (*A)[i][j] * x->get(j);
    return Point(res);
}

// =====================
// Задание 5: f(x) = 0.5*<x,Ax> + <b,x> + c как функциональный объект
// =====================
class QuadFunc {
private:
    Matrix A;
    Point b;
    double c;
public:
    QuadFunc(const Matrix& A_, const Point& b_, double c_) : A(A_), b(b_), c(c_) {}

    // сам функциональный объект: вызывается как f(x)
    double operator()(const Point& x) const {
        Point Ax = mul(&A, &x);
        return 0.5 * dot(&x, &Ax) + dot(&b, &x) + c;
    }

    // градиент квадратичной функции: grad f = A*x + b
    Point grad(const Point& x) const {
        return mul(&A, &x) + b;
    }

    // указатель на матрицу (нужен для точного шага)
    const Matrix* getA() const { return &A; }
};

// F(alpha) = f(x - alpha*d) - тоже функциональный объект, для золотого сечения
class LineFunc {
private:
    QuadFunc* f;   // указатель на нашу функцию f
    Point x, d;    // текущая точка и направление
public:
    LineFunc(QuadFunc* f_, const Point& x_, const Point& d_) : f(f_), x(x_), d(d_) {}

    double operator()(double alpha) const {
        Point t = x + d * (-alpha);
        return (*f)(t);
    }
};

// =====================
// Золотое сечение (из лаб 1-3), принимает УКАЗАТЕЛЬ на функциональный объект
// =====================
double golden(LineFunc* F, double a, double b, double eps) {
    double gr = (sqrt(5.0) - 1) / 2;
    while (b - a > eps) {
        double c = b - gr * (b - a);
        double d = a + gr * (b - a);
        if ((*F)(c) < (*F)(d)) b = d;
        else a = c;
    }
    return (a + b) / 2;
}

// =====================
// Метод Флетчера-Ривса (алгоритм 4.3)
// exact = true  -> точный шаг по формуле из п.4.4
// exact = false -> шаг через золотое сечение (п.4.4, случай 1)
// =====================
pair<Point, int> fletcher_reeves(QuadFunc* f, Point x, double eps, bool exact, double alpha_max) {
    int k = 0;
    Point g = f->grad(x);
    Point d = g;                          // (4.1): d1 = grad f(x1)

    while (g.norma() > eps) {             // Шаг 1: условие остановки
        double alpha;
        if (exact) {
            // п.4.4 случай 2: alpha = <grad f, d> / <d, A d>
            Point Ad = mul(f->getA(), &d);
            alpha = dot(&g, &d) / dot(&d, &Ad);
        } else {
            // п.4.4 случай 1: одномерная оптимизация F(alpha) = f(x - alpha*d)
            LineFunc F(f, x, d);
            alpha = golden(&F, 0, alpha_max, 1e-5);
        }

        Point xn = x + d * (-alpha);      // Шаг 4: x^{k+1} = x^k - alpha_k * d_k
        Point gn = f->grad(xn);

        // omega = grad f(x^{k+1})^2 / grad f(x^k)^2
        double w = (gn.norma() * gn.norma()) / (g.norma() * g.norma());
        d = gn + d * w;                   // (4.2): d_{k+1} = grad f(x^{k+1}) + omega * d_k

        x = xn;
        g = gn;
        k++;                              // Шаг 5
    }
    return make_pair(x, k);
}

// =====================
int main() {
    // Вариант 12
    Matrix A;
    A.push_back(vector<double>{4, 2, 1});
    A.push_back(vector<double>{2, 3, 1});
    A.push_back(vector<double>{1, 1, 1});
    Point b({-3, 2, 1});
    double c = 0;

    QuadFunc f(A, b, c);          // функциональный объект
    Point x0({0, 0, 0});          // начальное приближение
    double eps = 0.01;

    // Задание 2: два подхода к шагу и сравнение
    pair<Point, int> r1 = fletcher_reeves(&f, x0, eps, true, 10.0);
    cout << "Tochniy shag:  x* = "; r1.first.print();
    cout << ", f(x*) = " << f(r1.first) << ", k = " << r1.second << endl;

    pair<Point, int> r2 = fletcher_reeves(&f, x0, eps, false, 10.0);
    cout << "Zolotoe sechenie: x* = "; r2.first.print();
    cout << ", f(x*) = " << f(r2.first) << ", k = " << r2.second << endl;

    return 0;
}