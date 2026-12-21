#include <iostream>
#include <cmath>
#include <complex>
#include <iomanip>
#include <string>
#include <fstream>
#include <limits>
using namespace std;

const double eps = 1e-9;
const int max_iter = 200;
using C = complex<double>;
using Func = double (*)(double);
using ComplexFunc = C(*)(C);

bool equal_num(double a, double b, double rel_tol, double abs_tol) {
    double diff = fabs(a - b);
    double max_ab = fmax(fabs(a), fabs(b));
    double tol = fmax(abs_tol, rel_tol * max_ab);
    return diff == 0 || diff < tol;
}

// P1
double totalfunc1(double x) {
    double first = x * x * x;
    double second = -5 * x * x;
    double third = 12 * x;
    return first + second + third - 8;
}
double totalfunc2(double x) { return x - totalfunc1(x) / 5; }
double darfunc(double x) {
    double first = x * x * 3;
    double second = -5 * x * 2;
    double third = 12;
    return first + second + third;
}
C complex1(C x) { return x * x * x - 5.0 * x * x + 12.0 * x - 8.0; }

// P2
double f2(double x) { return exp(-x) - 4 * x; }
double g2(double x) { return exp(-x) / 4; }
double df2(double x) { return -exp(-x) - 4; }
C complex2(C x) { return exp(-x) - 4.0 * x; }

// P3
double f3(double x) { double t = x - 4; return t * t * t; }
double g3(double x) { return x - f3(x); }
double df3(double x) { return 3 * (x - 4) * (x - 4); }
C complex3(C x) { C t = x - 4.0; return t * t * t; }

// P4
double f4(double x) { return atan(x + 1); }
double g4(double x) { return x - f4(x); }
double df4(double x) { return 1 / (1 + (x + 1) * (x + 1)); }
C complex4(C x) { return atan(x + 1.0); }

ofstream steps_csv;
string current_problem, current_method;

void save_step(int iteration, C x, double step, double residual) {
    if (!steps_csv.is_open()) return;
    steps_csv << current_problem << "," << current_method << "," << iteration << ","
              << x.real() << "," << x.imag() << ",";
    if (isfinite(step) && step >= 0) steps_csv << step;
    steps_csv << ",";
    if (isfinite(residual)) steps_csv << residual;
    steps_csv << "\n";
}

struct Result {
    C x;
    int iterations;
    double step; // -1 means unavailable
    double residual;
    string status;
};

bool diverged(C x) {
    return !isfinite(x.real()) || !isfinite(x.imag()) || abs(x) > 1e12;
}

Result result(Func f, double x, int i, double step, string status) {
    return { C(x,0), i, step, fabs(f(x)), status };
}
bool opposite(double a, double b) {
    return (a < 0 && b>0) || (a > 0 && b < 0);
}

Result mid(Func f, double a, double b) {
    // Check the interval and endpoint roots.
    if (f(a) == 0) return result(f, a, 0, -1, "converged");
    if (f(b) == 0) return result(f, b, 0, -1, "converged");
    if (!opposite(f(a), f(b))) return result(f, a, 0, -1, "no_bracket");
    double c = a, prev = a, step = -1;
    for (int i = 1; i <= max_iter; i++) {
        c = (a + b) / 2;
        step = i > 1 ? fabs(c - prev) : -1;
        save_step(i, C(c, 0), step, fabs(f(c)));
        if (diverged(c)) return result(f, c, i, step, "diverged");
        if (f(c) == 0 || (i > 1 && equal_num(c, prev, 0, eps)))
            return result(f, c, i, step, "converged");
        if (opposite(f(a), f(c))) b = c;
        else a = c;
        prev = c;
    }
    return result(f, c, max_iter, step, "max_iter");
}

Result fixedpoint(Func f, Func g, double x0) {
    double step = -1;
    for (int i = 1; i <= max_iter; i++) {
        double x1 = g(x0);
        step = fabs(x1 - x0);
        save_step(i, C(x1, 0), step, fabs(f(x1)));
        if (diverged(x1)) return result(f, x1, i, step, "diverged");
        if (f(x1) == 0 || equal_num(x1, x0, 0, eps))
            return result(f, x1, i, step, "converged");
        x0 = x1;
    }
    return result(f, x0, max_iter, step, "max_iter");
}

Result newton(Func f, Func df, double x0) {
    double step = -1;
    for (int i = 1; i <= max_iter; i++) {
        if (f(x0) == 0) return result(f, x0, i - 1, step, "converged");
        if (df(x0) == 0) return result(f, x0, i - 1, step, "failed");
        double x1 = x0 - f(x0) / df(x0);
        step = fabs(x1 - x0);
        if (diverged(x1)) return result(f, x1, i, step, "diverged");
        if (f(x1) == 0 || equal_num(x1, x0, 0, eps))
            return result(f, x1, i, step, "converged");
        x0 = x1;
    }
    return result(f, x0, max_iter, step, "max_iter");
}

Result secant(Func f, double x0, double x1) {
    // Use equal_num for approximate comparisons, but exact zero for division.
    double step = -1;
    for (int i = 1; i <= max_iter; i++) {
        double f0 = f(x0), f1 = f(x1);
        double denom = f1 - f0;
        if (denom == 0) return result(f, x1, i - 1, step, "failed");
        double x_next = x1 - f1 * (x1 - x0) / denom;
        step = fabs(x_next - x1);
        save_step(i, C(x_next, 0), step, fabs(f(x_next)));
        if (diverged(x_next)) return result(f, x_next, i, step, "diverged");
        if (f(x_next) == 0 || equal_num(x_next, x1, 0, eps))
            return result(f, x_next, i, step, "converged");
        x0 = x1;
        x1 = x_next;
    }
    return result(f, x1, max_iter, step, "max_iter");
}

Result false_position(Func f, double a, double b) {
    double fa = f(a), fb = f(b);
    if (fa == 0) return result(f, a, 0, -1, "converged");
    if (fb == 0) return result(f, b, 0, -1, "converged");
    if (!opposite(fa, fb)) return result(f, a, 0, -1, "no_bracket");
    double xr = a, prev = xr, step = -1;
    for (int i = 1; i <= max_iter; i++) {
        double denom = fb - fa;
        if (denom == 0) return result(f, xr, i - 1, step, "failed");
        xr = (a * fb - b * fa) / denom;
        step = i > 1 ? fabs(xr - prev) : -1;
        save_step(i, C(xr, 0), step, fabs(f(xr)));
        if (diverged(xr)) return result(f, xr, i, step, "diverged");
        double fr = f(xr);
        if (fr == 0 || (i > 1 && equal_num(xr, prev, 0, eps)))
            return result(f, xr, i, step, "converged");
        if (opposite(fa, fr)) { b = xr; fb = fr; }
        else { a = xr; fa = fr; }
        prev = xr;
    }
    return result(f, xr, max_iter, step, "max_iter");
}

Result muller(ComplexFunc f, C x0, C x1, C x2) {
    double step = -1;
    for (int i = 1; i <= max_iter; i++) {
        C h1 = x1 - x0, h2 = x2 - x1;
        if (abs(h1) == 0 || abs(h2) == 0 || abs(h1 + h2) == 0)
            return { x2,i - 1,step,abs(f(x2)),"failed" };
        C d1 = (f(x1) - f(x0)) / h1;
        C d2 = (f(x2) - f(x1)) / h2;
        C a = (d2 - d1) / (h2 + h1);
        C b = d2 + h2 * a;
        C c = f(x2);
        C D = sqrt(b * b - 4.0 * a * c);
        C denom = abs(b + D) > abs(b - D) ? b + D : b - D;
        if (abs(denom) == 0)
            return { x2,i - 1,step,abs(c),"failed" };
        C x_next = x2 - 2.0 * c / denom;
        step = abs(x_next - x2);
        if (diverged(x_next))
            return { x_next,i,step,abs(f(x_next)),"diverged" };
        if (abs(f(x_next)) == 0 || step < eps)
            return { x_next,i,step,abs(f(x_next)),"converged" };
        x0 = x1;
        x1 = x2;
        x2 = x_next;
    }
    return { x2,max_iter,step,abs(f(x2)),"max_iter" };
}

void print(string method, Result r) {
    cout << method << "\n  Root: " << r.x.real();
    if (r.x.imag() != 0) cout << (r.x.imag() > 0 ? " + " : " - ") << fabs(r.x.imag()) << "i";
    cout << "\n  Iterations: " << r.iterations << "\n  Step: ";
    if (r.step < 0) cout << "-";
    else cout << r.step;
    cout << "\n  Residual: " << r.residual
        << "\n  Status: " << r.status << "\n\n";
}

void run(string name, Func f, Func g, Func df, ComplexFunc cf,
    double a, double b, double x0) {
    current_problem = name;
    cout << "\n========== " << name << " (Set D) ==========\n\n";
    current_method = "Bisection";
    print("Bisection", mid(f, a, b));
    current_method = "False position";
    print("False position", false_position(f, a, b));
    current_method = "Fixed point";
    print("Fixed point", fixedpoint(f, g, x0));
    current_method = "Secant";
    print("Secant", secant(f, a, b));
    current_method = "Newton-Raphson";
    print("Newton-Raphson", newton(f, df, x0));
    current_method = "Muller";
    print("Muller", muller(cf, a, (a + b) / 2, b));
}

void next_problem() {
    cout << "Press Enter for the next problem...";
    cin.get();
}

int main() {
    cout << setprecision(15);
    // File is saved in Visual Studio's current working directory.
    steps_csv.open("steps.csv");
    if (!steps_csv) cerr << "Could not open steps.csv for writing.\n";
    else {
        steps_csv << setprecision(17);
        steps_csv << "problem,method,iteration,x_real,x_imag,step,residual\n";
    }
    run("P1", totalfunc1, totalfunc2, darfunc, complex1, -0.5, 3, 2.2);
    current_method = "Muller (extra start)";
    print("Muller (extra start)", muller(complex1, 2, 3, 4));
    next_problem();
    run("P2", f2, g2, df2, complex2, 0, 1, 0.5);
    next_problem();
    run("P3", f3, g3, df3, complex3, 3, 5.5, 5.5);
    next_problem();
    run("P4", f4, g4, df4, complex4, -5, 5, -3);
    return 0;
}