/*
 * 使用四階 Runge-Kutta (RK4) 方法求解二階、三階、四階常微分方程，並與解析解比對驗算。
 * 做法：把 n 階 ODE 化成 n 個一階聯立方程 Y' = F(x, Y)，再用 RK4 推進。
 * 編譯：gcc -O2 -o rk4_ode rk4_ode.c -lm
 */
#include <stdio.h>
#include <math.h>

#define MAXN 4

typedef void (*Deriv)(double x, const double *Y, double *dY);

/* RK4 推進一步 (n 個方程) */
void rk4_step(Deriv f, int n, double x, double *Y, double h)
{
    double k1[MAXN], k2[MAXN], k3[MAXN], k4[MAXN], T[MAXN];
    int i;
    f(x, Y, k1);
    for (i = 0; i < n; i++) T[i] = Y[i] + h / 2 * k1[i];
    f(x + h / 2, T, k2);
    for (i = 0; i < n; i++) T[i] = Y[i] + h / 2 * k2[i];
    f(x + h / 2, T, k3);
    for (i = 0; i < n; i++) T[i] = Y[i] + h * k3[i];
    f(x + h, T, k4);
    for (i = 0; i < n; i++)
        Y[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
}

/* 題目 1 (二階): y'' + 3y' + 2y = 6e^x, y(0)=3, y'(0)=0
   解析解 y = 3e^{-x} - e^{-2x} + e^x */
void f2(double x, const double *Y, double *dY)
{
    dY[0] = Y[1];
    dY[1] = 6 * exp(x) - 3 * Y[1] - 2 * Y[0];
}
double exact2(double x) { return 3 * exp(-x) - exp(-2 * x) + exp(x); }

/* 題目 2 (三階): y''' + 4y' = 8x, y(0)=1, y'(0)=2, y''(0)=-2
   解析解 y = cos2x + sin2x + x^2 */
void f3(double x, const double *Y, double *dY)
{
    dY[0] = Y[1];
    dY[1] = Y[2];
    dY[2] = 8 * x - 4 * Y[1];
}
double exact3(double x) { return cos(2 * x) + sin(2 * x) + x * x; }

/* 題目 3 (四階): y'''' + 5y'' + 4y = 4x^2 + 10, y(0)=1, y'(0)=2, y''(0)=1, y'''(0)=-8
   解析解 y = cos x + sin2x + x^2 */
void f4(double x, const double *Y, double *dY)
{
    dY[0] = Y[1];
    dY[1] = Y[2];
    dY[2] = Y[3];
    dY[3] = 4 * x * x + 10 - 5 * Y[2] - 4 * Y[0];
}
double exact4(double x) { return cos(x) + sin(2 * x) + x * x; }

/* 以步長 h 從 0 解到 xend，回傳整個區間上的最大誤差；print=1 時每 4 步印一列 */
double solve(Deriv f, double (*exact)(double), int n, const double *Y0,
             double h, double xend, int print)
{
    double Y[MAXN], x = 0.0, err, maxerr = 0.0;
    int i, steps = (int)(xend / h + 0.5);
    for (i = 0; i < n; i++) Y[i] = Y0[i];
    if (print) {
        printf("%5s %16s %16s %12s\n", "x", "RK4 y", "Exact y", "Abs error");
        printf("%5.1f %16.10f %16.10f %12.3e\n", x, Y[0], exact(x), 0.0);
    }
    for (i = 1; i <= steps; i++) {
        rk4_step(f, n, x, Y, h);
        x = i * h;
        err = fabs(Y[0] - exact(x));
        if (err > maxerr) maxerr = err;
        if (print && i % 4 == 0)
            printf("%5.1f %16.10f %16.10f %12.3e\n", x, Y[0], exact(x), err);
    }
    return maxerr;
}

int main(void)
{
    const char *title[3] = {
        "2nd order: y'' + 3y' + 2y = 6e^x, y(0)=3, y'(0)=0\n"
        "Exact: y = 3e^(-x) - e^(-2x) + e^x",
        "3rd order: y''' + 4y' = 8x, y(0)=1, y'(0)=2, y''(0)=-2\n"
        "Exact: y = cos2x + sin2x + x^2",
        "4th order: y'''' + 5y'' + 4y = 4x^2 + 10, y(0)=1, y'(0)=2, y''(0)=1, y'''(0)=-8\n"
        "Exact: y = cos x + sin2x + x^2"
    };
    Deriv fs[3] = {f2, f3, f4};
    double (*ex[3])(double) = {exact2, exact3, exact4};
    int ns[3] = {2, 3, 4};
    double Y0[3][MAXN] = {{3, 0}, {1, 2, -2}, {1, 2, 1, -8}};
    double hs[4] = {0.2, 0.1, 0.05, 0.025};
    double xend = 2.0, prev, err;
    int p, k;

    for (p = 0; p < 3; p++) {
        printf("========================================================================\n");
        printf("%s\nRK4, h = 0.1, interval [0, 2]\n", title[p]);
        solve(fs[p], ex[p], ns[p], Y0[p], 0.1, xend, 1);

        /* 收斂階驗證：h 減半，誤差應約縮為 1/16 */
        printf("Convergence check (max error over [0, 2]):\n");
        prev = 0.0;
        for (k = 0; k < 4; k++) {
            err = solve(fs[p], ex[p], ns[p], Y0[p], hs[k], xend, 0);
            if (k == 0)
                printf("  h = %-6g max error = %.3e\n", hs[k], err);
            else
                printf("  h = %-6g max error = %.3e  ratio = %6.2f  order p = %.2f\n",
                       hs[k], err, prev / err, log2(prev / err));
            prev = err;
        }
    }
    return 0;
}
