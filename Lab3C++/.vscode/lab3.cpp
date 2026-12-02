#include <iostream>
#include <vector>
#include <cmath>
#include <functional>
#include <iomanip>

using namespace std;

class Point {
private:
    vector<double> coords;
 
public:
    Point(const vector<double>& values = {}) : coords(values) {}
    
    double operator[](size_t i) const { return coords[i]; }
    size_t size() const { return coords.size(); }
 
    Point operator+(const Point& other) const {
        vector<double> result(coords.size());
        for (size_t i = 0; i < coords.size(); ++i) {
            result[i] = coords[i] + other.coords[i];
        }
        return Point(result);
    }

    Point operator-(const Point& other) const {
        vector<double> result(coords.size());
        for (size_t i = 0; i < coords.size(); ++i) {
            result[i] = coords[i] - other.coords[i];
        }
        return Point(result);
    }
 
    Point operator*(double scalar) const {
        vector<double> result(coords.size());
        for (size_t i = 0; i < coords.size(); ++i) {
            result[i] = coords[i] * scalar;
        }
        return Point(result);
    }

    double norm() const {
        double sum = 0.0;
        for (size_t i = 0; i < coords.size(); ++i) {
            sum += coords[i] * coords[i];
        }
        return sqrt(sum);
    }

    void print() const {
        cout << "(";
        for (size_t i = 0; i < coords.size(); ++i) {
            cout << fixed << setprecision(6) << coords[i];
            if (i < coords.size() - 1) cout << ", ";
        }
        cout << ")";
    }
};

Point operator*(double scalar, const Point& p) {
    return p * scalar;
}

double func(const Point& p) {
    return exp(p[0] + p[1]) + pow(p[0], 2) + pow(p[1], 2);
}

// Градиент: df/dx1 = e^(x1+x2) + 2*x1, df/dx2 = e^(x1+x2) + 2*x2
Point grad_function(const Point& p) {
    double df_dx1 = exp(p[0] + p[1]) + 2.0 * p[0];
    double df_dx2 = exp(p[0] + p[1]) + 2.0 * p[1];
    return Point(vector<double>{df_dx1, df_dx2});
}


double goldenSection(double a, double b, double eps, function<double(double)> func) {
    const double tau = (sqrt(5.0) - 1.0) / 2.0;
    double x_k = a + (1.0 - tau) * (b - a);
    double y_k = a + tau * (b - a);
    double f_x = func(x_k);
    double f_y = func(y_k);

    while (b - a > eps) {
        if (f_x > f_y) {
            a = x_k;
            x_k = y_k;
            f_x = f_y;
            y_k = a + tau * (b - a);
            f_y = func(y_k);
        } else {
            b = y_k;
            y_k = x_k;
            f_y = f_x;
            x_k = a + (1.0 - tau) * (b - a);
            f_x = func(x_k);
        }
    }
    return (a + b) / 2.0;
}

Point gradientDescentArmijo(Point x0, double eps, double alpha0, double gamma, double theta, int& iterations, 
                            function<double(const Point&)> f, function<Point(const Point&)> grad_f) {
    Point x = x0;
    iterations = 0;

    while (true) {
        Point g = grad_f(x);
        double g_norm = g.norm();

        if (g_norm <= eps) {
            break;
        }

        double alpha = alpha0;
        while (f(x - alpha * g) > f(x) - gamma * alpha * (g_norm * g_norm)) {
            alpha *= theta;
        }

        x = x - alpha * g;
        iterations++;
    }
    return x;
}

Point steepestDescent(Point x0, double eps, int& iterations, 
                      function<double(const Point&)> f, function<Point(const Point&)> grad_f) {
    Point x = x0;
    iterations = 0;

    while (true) {
        Point g = grad_f(x);
        double g_norm = g.norm();

        if (g_norm <= eps) {
            break;
        }

        auto F_alpha = [x, g, &f](double alpha) -> double {
            return f(x - alpha * g);
        };

        double alpha = goldenSection(0.0, 2.0, 1e-4, F_alpha);

        x = x - alpha * g;
        iterations++;
    }
    return x;
}

int main() {
    Point start_point(vector<double>{3.0, 2.0});
    double eps = 0.01; 
    int iters = 0;

    cout << "Начальная точка: "; start_point.print(); cout << "\n\n";

    cout << "1. Градиентный метод с правилом Армихо:" << endl;
    
    Point res_armijo = gradientDescentArmijo(start_point, eps, 1.0, 0.1, 0.5, iters, func, grad_function);
    cout << "   Точка минимума: "; res_armijo.print();
    cout << "\n   Значение функции f(x*): " << func(res_armijo)
         << "\n   Количество итераций: " << iters << "\n\n";

    cout << "2. Метод наискорейшего спуска:" << endl;
    Point res_steepest = steepestDescent(start_point, eps, iters, func, grad_function);
    cout << "   Точка минимума: "; res_steepest.print();
    cout << "\n   Значение функции f(x*): " << func(res_steepest)
         << "\n   Количество итераций: " << iters << "\n\n";

    cout << "3. Анализ влияния параметров правила Армихо (при alpha0 = 1.0):" << endl;
    int it1, it2, it3;

    gradientDescentArmijo(start_point, eps, 1.0, 0.1, 0.5, it1, func, grad_function); 
    gradientDescentArmijo(start_point, eps, 1.0, 0.4, 0.5, it2, func, grad_function);
    gradientDescentArmijo(start_point, eps, 1.0, 0.1, 0.1, it3, func, grad_function);
    
    cout << "   Базовые параметры (gamma=0.1, theta=0.5): " << it1 << " итераций" << endl;
    cout << "   Строгое требование (gamma=0.4, theta=0.5): " << it2 << " итераций" << endl;
    cout << "   Агрессивное дробление (gamma=0.1, theta=0.1): " << it3 << " итераций" << endl;

    return 0;
}