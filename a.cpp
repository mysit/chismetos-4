#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
//
using namespace std;

vector<double> f(vector<double> x) {
    vector<double> f(2);
    f[0] = x[0] * x[0] + x[1] * x[1] - 4.0;   // x^2 + y^2 = 4
    f[1] = x[0] * x[1] - 1.0;                // x*y = 1
    return f;
}

vector<vector<double>> finiteDifferenceJacobian(vector<double>& x, double h = 1e-7) {
    int n = x.size();
    vector<vector<double>> J(n, vector<double>(n, 0.0));
    vector<double> fx = f(x);

    for (int j = 0; j < n; j++) {
        vector<double> xh = x;
        xh[j] += h;
        vector<double> fxh = f(xh);
        for (int i = 0; i < n; i++) {
            J[i][j] = (fxh[i] - fx[i]) / h;
        }
    }
    return J;
}

vector<double> solveLinearSystem(vector<vector<double>> A, vector<double> b) {
    int n = A.size();

    // Прямой ход (с выбором главного элемента)
    for (int k = 0; k < n; k++) {
        // Поиск главного элемента
        int maxRow = k;
        for (int i = k + 1; i < n; i++) {
            if (fabs(A[i][k]) > fabs(A[maxRow][k]))
                maxRow = i;
        }
        swap(A[k], A[maxRow]);
        swap(b[k], b[maxRow]);

        // Исключение
        for (int i = k + 1; i < n; i++) {
            double factor = A[i][k] / A[k][k];
            for (int j = k; j < n; j++)
                A[i][j] -= factor * A[k][j];
            b[i] -= factor * b[k];
        }
    }

    // Обратный ход
    vector<double> x(n, 0.0);
    for (int i = n - 1; i >= 0; i--) {
        x[i] = b[i];
        for (int j = i + 1; j < n; j++)
            x[i] -= A[i][j] * x[j];
        x[i] /= A[i][i];
    }
    return x;
}

vector<double> newtonDifferenceMethod(vector<double> x0, double eps = 1e-8, int maxIter = 100) {
    int n = x0.size();
    vector<double> x = x0;

    cout << "Разностный метод Ньютона\n";
    cout << "========================\n";
    cout << "Начальное приближение: ";
    for (auto v : x) cout << fixed << setprecision(6) << v << " ";
    cout << "\n\n";

    for (int iter = 0; iter < maxIter; iter++) {
        vector<double> fx = f(x);

        // Проверка нормы невязки
        double norm = 0.0;
        for (int i = 0; i < n; i++) {
            norm += fx[i] * fx[i];
        }
        norm = sqrt(norm);

        cout << "Итерация " << iter + 1 << ": ";
        for (int v = 0; v < x.size();v++) {
            cout << fixed << setprecision(8) << x[v] << "  ";
        }
        cout << "|F(x)| = " << scientific << norm << "\n";

        if (norm < eps) {
            cout << "\nСходимость достигнута на итерации " << iter + 1 << "\n";
            break;
        }

        // Вычисление якобиана через конечные разности
        vector<vector<double>> J = finiteDifferenceJacobian(x);

        // Решение системы J * dx = -F(x)
        vector<double> negF(n);
        for (int i = 0; i < n; i++) negF[i] = -fx[i];

        vector<double> dx = solveLinearSystem(J, negF);

        // Обновление приближения
        for (int i = 0; i < n; i++)
            x[i] += dx[i];
    }

    return x;
}

int main() {
    // Начальное приближение
    vector<double> x0 = { 1.5, 1.5 };

    vector<double> solution = newtonDifferenceMethod(x0);

    cout << "\n========================\n";
    cout << "Решение:\n";
    cout << "  x = " << fixed << setprecision(10) << solution[0] << "\n";
    cout << "  y = " << fixed << setprecision(10) << solution[1] << "\n";

    // Проверка
    vector<double> fx = f(solution);
    cout << "\nПроверка F(x):\n";
    cout << "  f1 = " << fx[0] << "\n";
    cout << "  f2 = " << fx[1] << "\n";

    // Аналитическое решение: x^2+y^2=4, xy=1
    // x = sqrt(2+sqrt(3)) ≈ 1.93185, y = 1/x ≈ 0.51764
    cout << "\nАналитическое решение:\n";
    double xa = sqrt(2.0 + sqrt(3.0));
    double ya = 1.0 / xa;
    cout << "  x = " << xa << "\n";
    cout << "  y = " << ya << "\n";

    int l; cin >> l;
}
