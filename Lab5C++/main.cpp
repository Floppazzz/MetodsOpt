#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <utility>
#include <chrono>
#include <functional>

using namespace std;

const int N = 2;

class Point {
private:
    vector<double> coords;

public:
    Point() {}

    Point(vector<double> c) : coords(c) {}

    Point(initializer_list<double> init) : coords(init) {}

    Point operator+(const Point& p) const {
        vector<double> res(N);
        for (int i = 0; i < N; i++) {
            res[i] = coords[i] + p.coords[i];
        }
        return Point(res);
    }

    Point operator-(const Point& p) const {
        vector<double> res(N);
        for (int i = 0; i < N; i++) {
            res[i] = coords[i] - p.coords[i];
        }
        return Point(res);
    }

    Point operator*(double s) const {
        vector<double> res(N);
        for (int i = 0; i < N; i++) {
            res[i] = coords[i] * s;
        }
        return Point(res);
    }

    double norma() const {
        double sum = 0;
        for (int i = 0; i < N; i++) {
            sum += coords[i] * coords[i];
        }
        return sqrt(sum);
    }

    double get(int i) const { return coords[i]; }

    void print() const {
        cout << fixed << setprecision(4) << "(";
        for (int i = 0; i < N; i++) {
            cout << coords[i];
            if (i < N - 1) cout << ", ";
        }
        cout << ")";
    }
};

double dot(const Point& a, const Point& b) {
    double s = 0;
    for (int i = 0; i < N; i++) {
        s += a.get(i) * b.get(i);
    }
    return s;
}

Point mulMatVec(const vector<vector<double>>& A, const Point& x) {
    vector<double> res(N, 0.0);
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            res[i] += A[i][j] * x.get(j);
        }
    }
    return Point(res);
}

vector<vector<double>> invertMatrix2x2(const vector<vector<double>>& A) {
    double det = A[0][0] * A[1][1] - A[0][1] * A[1][0];
    vector<vector<double>> inv(2, vector<double>(2));
    inv[0][0] = A[1][1] / det;
    inv[0][1] = -A[0][1] / det;
    inv[1][0] = -A[1][0] / det;
    inv[1][1] = A[0][0] / det;
    return inv;
}

// Вариант 2: f(x1, x2) = e^(x1) + (x1 + x2)^4 + e^(2*x2)
double f_variant2(const Point& p, int& f_count) {
    f_count++;
    double x1 = p.get(0);
    double x2 = p.get(1);
    double s = x1 + x2;
    return exp(x1) + pow(s, 4) + exp(2.0 * x2);
}

// df/dx1 = e^(x1) + 4(x1+x2)^3, df/dx2 = 4(x1+x2)^3 + 2e^(2*x2)
Point grad_f_variant2(const Point& p, int& grad_count) {
    grad_count++;
    double x1 = p.get(0);
    double x2 = p.get(1);
    double s = x1 + x2;
    double s3 = s * s * s; // (x1+x2)^3
    double df_dx1 = exp(x1) + 4.0 * s3;
    double df_dx2 = 4.0 * s3 + 2.0 * exp(2.0 * x2);
    return Point{df_dx1, df_dx2};
}

vector<vector<double>> hessian_f_variant2(const Point& p) {
    double x1 = p.get(0);
    double x2 = p.get(1);
    double s = x1 + x2;
    double s2 = s * s; // (x1+x2)^2

    vector<vector<double>> H(2, vector<double>(2));
    H[0][0] = exp(x1) + 12.0 * s2;
    H[0][1] = 12.0 * s2;
    H[1][0] = 12.0 * s2;
    H[1][1] = 12.0 * s2 + 4.0 * exp(2.0 * x2);
    return H;
}

struct Result {
    Point x;
    int iterations;
    int f_evals;
    int grad_evals;
    double time_ms;
};

double goldenSection(function<double(double)> F, double a, double b, double eps) {
    double gr = (sqrt(5.0) - 1.0) / 2.0;
    while (b - a > eps) {
        double c = b - gr * (b - a);
        double d = a + gr * (b - a);
        if (F(c) < F(d)) {
            b = d;
        } else {
            a = c;
        }
    }
    return (a + b) / 2.0;
}

Result gradientArmijo(Point x0, double eps, double alpha0, double gamma, double theta,
                      function<double(const Point&, int&)> f,
                      function<Point(const Point&, int&)> grad_f) {
    Result res;
    res.f_evals = 0;
    res.grad_evals = 0;
    auto start = chrono::high_resolution_clock::now();

    Point x = x0;
    int k = 0;

    while (true) {
        Point g = grad_f(x, res.grad_evals);
        double g_norm = g.norma();

        if (g_norm <= eps) break;

        double alpha = alpha0;
        double f_x = f(x, res.f_evals);
        double g_norm_sq = g_norm * g_norm;

        while (f(x - g * alpha, res.f_evals) > f_x - gamma * alpha * g_norm_sq) {
            alpha *= theta;
        }

        x = x - g * alpha;
        k++;
    }

    auto end = chrono::high_resolution_clock::now();
    res.x = x;
    res.iterations = k;
    res.time_ms = chrono::duration<double, milli>(end - start).count();
    return res;
}

Result steepestDescent(Point x0, double eps, double alpha_max,
                       function<double(const Point&, int&)> f,
                       function<Point(const Point&, int&)> grad_f) {
    Result res;
    res.f_evals = 0;
    res.grad_evals = 0;
    auto start = chrono::high_resolution_clock::now();

    Point x = x0;
    int k = 0;

    while (true) {
        Point g = grad_f(x, res.grad_evals);
        double g_norm = g.norma();

        if (g_norm <= eps) break;

        auto F_alpha = [&x, &g, &f, &res](double alpha) -> double {
            return f(x - g * alpha, res.f_evals);
        };

        double alpha = goldenSection(F_alpha, 0.0, alpha_max, 1e-5);
        x = x - g * alpha;
        k++;
    }

    auto end = chrono::high_resolution_clock::now();
    res.x = x;
    res.iterations = k;
    res.time_ms = chrono::duration<double, milli>(end - start).count();
    return res;
}

// Ньютон-Рафсон
Result newtonArmijo(Point x0, double eps, double alpha0, double gamma, double theta,
                    function<double(const Point&, int&)> f,
                    function<Point(const Point&, int&)> grad_f,
                    function<vector<vector<double>>(const Point&)> hessian) {
    Result res;
    res.f_evals = 0;
    res.grad_evals = 0;
    auto start = chrono::high_resolution_clock::now();

    Point x = x0;
    int k = 0;

    while (true) {
        Point g = grad_f(x, res.grad_evals);
        double g_norm = g.norma();

        if (g_norm <= eps) break;

        vector<vector<double>> H = hessian(x);
        vector<vector<double>> H_inv = invertMatrix2x2(H);
        Point H_inv_g = mulMatVec(H_inv, g); // H^{-1} * grad

        double alpha = alpha0;
        double f_x = f(x, res.f_evals);
        double g_Hinv_g = dot(g, H_inv_g); // <grad, H^{-1} grad>

        while (f(x - H_inv_g * alpha, res.f_evals) > f_x - gamma * alpha * g_Hinv_g) {
            alpha *= theta;
        }

        x = x - H_inv_g * alpha;
        k++;
    }

    auto end = chrono::high_resolution_clock::now();
    res.x = x;
    res.iterations = k;
    res.time_ms = chrono::duration<double, milli>(end - start).count();
    return res;
}

// Ньютон-Рафсон с точным поиском
Result newtonExact(Point x0, double eps, double alpha_max,
                   function<double(const Point&, int&)> f,
                   function<Point(const Point&, int&)> grad_f,
                   function<vector<vector<double>>(const Point&)> hessian) {
    Result res;
    res.f_evals = 0;
    res.grad_evals = 0;
    auto start = chrono::high_resolution_clock::now();

    Point x = x0;
    int k = 0;

    while (true) {
        Point g = grad_f(x, res.grad_evals);
        double g_norm = g.norma();

        if (g_norm <= eps) break;

        vector<vector<double>> H = hessian(x);
        vector<vector<double>> H_inv = invertMatrix2x2(H);
        Point d = mulMatVec(H_inv, g); // направление Ньютона: H^{-1} * grad

        auto F_alpha = [&x, &d, &f, &res](double alpha) -> double {
            return f(x - d * alpha, res.f_evals);
        };

        double alpha = goldenSection(F_alpha, 0.0, alpha_max, eps);
        x = x - d * alpha;
        k++;
    }

    auto end = chrono::high_resolution_clock::now();
    res.x = x;
    res.iterations = k;
    res.time_ms = chrono::duration<double, milli>(end - start).count();
    return res;
}

void printResult(const Result& r) {
    int dummy = 0;
    cout << "  x*       = ";
    r.x.print();
    cout << "\n  f(x*)    = " << fixed << setprecision(6) << f_variant2(r.x, dummy);
    cout << "\n  Итераций = " << r.iterations;
    cout << "\n  f(x)     = " << r.f_evals;
    cout << "\n  grad f   = " << r.grad_evals;
    cout << "\n  Время    = " << fixed << setprecision(3) << r.time_ms << " мс\n\n";
}

void printTableRow(const string& name, const Result& r) {
    int dummy = 0;
    cout << left << setw(40) << name
         << right << setw(8) << r.iterations
         << setw(9) << r.f_evals
         << setw(8) << r.grad_evals
         << setw(12) << fixed << setprecision(3) << r.time_ms
         << setw(14) << fixed << setprecision(6) << f_variant2(r.x, dummy)
         << "\n";
}

int main() {
    Point x0 = {0.0, 0.0};
    double eps = 0.01;

    cout << "Лабораторная работа 5. Метод Ньютона.\n";
    cout << "Вариант 2: f(x1, x2) = e^(x1) + (x1 + x2)^4 + e^(2*x2)\n";
    cout << "Начальная точка: "; x0.print();
    cout << "\nТочность: eps = " << eps << "\n\n";

    cout << "1. Градиентный метод с правилом Армихо:\n";
    Result r1 = gradientArmijo(x0, eps, 1.0, 0.1, 0.5, f_variant2, grad_f_variant2);
    printResult(r1);

    cout << "2. Метод наискорейшего спуска:\n";
    Result r2 = steepestDescent(x0, eps, 10.0, f_variant2, grad_f_variant2);
    printResult(r2);

    cout << "3. Метод Ньютона-Рафсона с модифицированным правилом Армихо:\n";
    Result r3 = newtonArmijo(x0, eps, 1.0, 0.1, 0.5, f_variant2, grad_f_variant2, hessian_f_variant2);
    printResult(r3);

    cout << "4. Метод Ньютона-Рафсона с точным линейным поиском:\n";
    Result r4 = newtonExact(x0, eps, 10.0, f_variant2, grad_f_variant2, hessian_f_variant2);
    printResult(r4);

    cout << string(91, '-') << "\n";
    cout << left << setw(40) << "Method"
         << right << setw(8) << "Iter."
         << setw(9) << "f evals"
         << setw(8) << "grad"
         << setw(12) << "Time, ms"
         << setw(14) << "f(x*)" << "\n";
    cout << string(91, '-') << "\n";
    printTableRow("Gradient method (Armijo)", r1);
    printTableRow("Steepest descent", r2);
    printTableRow("Newton-Raphson (Armijo)", r3);
    printTableRow("Newton-Raphson (exact line search)", r4);
    cout << string(91, '-') << "\n";

    return 0;
}
