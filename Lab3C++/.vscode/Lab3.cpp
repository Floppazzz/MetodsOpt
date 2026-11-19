#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <functional>
#include <utility>
using namespace std;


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
        cout << "(" << fixed << setprecision(4)
             << coords[0] << ", " << coords[1] << ")";
    }
};

//f = e^x1 + (x1 + x2)^4 + e^(2*x2)
double f(const Point& p) {
    double x1 = p.get(0), x2 = p.get(1);
    return exp(x1) + pow(x1 + x2, 4) + exp(2.0 * x2);
}

// градиент
Point grad_f(const Point& p) {
    double x1 = p.get(0), x2 = p.get(1);
    double df_dx1 = exp(x1) + 4.0 * pow(x1 + x2, 3);
    double df_dx2 = 4.0 * pow(x1 + x2, 3) + 2.0 * exp(2.0 * x2);
    return Point({df_dx1, df_dx2});
}

// Шаг по правилу Армихо
double armijo(const Point& x, const Point& g,
              double alpha, double gamma, double theta,
              function<double(const Point&)> f) 
{
    double g2 = g.norma() * g.norma();
    while (f(x + g * (-alpha)) > f(x) - gamma * alpha * g2)
        alpha *= theta;
    return alpha;
}

// градиентный метод с шагом по Армихо
pair<Point,int> gradient_armijo(Point x, double eps,
                                double alpha, double gamma, double theta,
                                function<double(const Point&)> f,
                                function<Point(const Point&)> grad_f)
{
    int k = 0;
    while (grad_f(x).norma() > eps) {
        Point g = grad_f(x);
        double a = armijo(x, g, alpha, gamma, theta, f);
        x = x + g * (-a);
        k++;
    }
    return make_pair(x, k);
}


// Метод золотого сечения
double golden(function<double(double)> F, double a, double b, double eps) {
    double gr = (sqrt(5.0) - 1) / 2;
    while (b - a > eps) {
        double c = b - gr * (b - a);
        double d = a + gr * (b - a);
        if (F(c) < F(d)) b = d;
        else a = c;
    }
    return (a + b) / 2;
}

// метод наискорейшего спуска
pair<Point,int> steepest(Point x, double eps, double alpha_max,
                         function<double(const Point&)> f,
                         function<Point(const Point&)> grad_f)
{
    int k = 0;
    while (grad_f(x).norma() > eps) {
        Point g = grad_f(x);
        auto F = [&](double alpha) { return f(x + g * (-alpha)); };
        double a = golden(F, 0, alpha_max, 1e-5);
        x = x + g * (-a);
        k++;
    }
    return make_pair(x, k);
}

int main() {
    Point x0({0.0, 0.0});   // начальное приближение
    double eps = 0.01;      // точность по методичке

    pair<Point, int> r1 = gradient_armijo(x0, eps, 1.0, 0.5, 0.5, f, grad_f);
    cout << "Armijo: x* = "; r1.first.print();
    cout << ", f(x*) = " << f(r1.first)
         << ", k = " << r1.second << endl << endl;

    //  влияние alpha 
    double alphas[] = {0.1, 1.0, 10.0};
    cout << "alpha (gamma=0.5, theta=0.5):\n";
    for (int i = 0; i < 3; i++) {
        auto r = gradient_armijo(x0, eps, alphas[i], 0.5, 0.5, f, grad_f);
        cout << "  alpha=" << alphas[i]
             << ": k=" << r.second << endl;
    }
    //  влияние gamma 
    double gammas[] = {0.1, 0.3, 0.5, 0.9};
    cout << "gamma (alpha=1, theta=0.5):\n";
    for (int i = 0; i < 4; i++) {
        auto r = gradient_armijo(x0, eps, 1.0, gammas[i], 0.5, f, grad_f);
        cout << "  gamma=" << gammas[i]
             << ": k=" << r.second << endl;
    }

    // влияние theta 
    double thetas[] = {0.1, 0.3, 0.5, 0.9};
    cout << "theta (alpha=1, gamma=0.5):\n";
    for (int i = 0; i < 4; i++) {
        auto r = gradient_armijo(x0, eps, 1.0, 0.5, thetas[i], f, grad_f);
        cout << "  theta=" << thetas[i]
             << ": k=" << r.second << endl;
    }
    cout << endl;

    pair<Point, int> r2 = steepest(x0, eps, 10.0, f, grad_f);
    cout << "Steepest: x* = "; r2.first.print();
    cout << ", f(x*) = " << f(r2.first)
         << ", k = " << r2.second << endl;

    return 0;
}