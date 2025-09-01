#include <iostream>
#include <vector>
#include <string>
#include <algorithm>
#include <cctype>
#include <cmath>
using namespace std;

// ===================== Big Integer Base Conversion =====================
// Decode base-N string into decimal stored as long double (approximation)
// For very large integers, we can’t keep exact precision, but enough to solve equations.
bool decodeValue(const string &value, int base, long double &result) {
    result = 0.0L;
    for (char ch : value) {
        int digit;
        if (isdigit(ch)) digit = ch - '0';
        else if (isalpha(ch)) digit = 10 + (tolower(ch) - 'a');
        else return false; // invalid char
        if (digit >= base) return false;

        result = result * base + digit;
    }
    return true;
}

// ===================== Gaussian Elimination Solver =====================
vector<long double> solveSystem(vector<vector<long double>> A, vector<long double> b) {
    int n = A.size();
    for (int i = 0; i < n; i++) {
        // Pivot selection
        int pivot = i;
        for (int j = i + 1; j < n; j++)
            if (fabsl(A[j][i]) > fabsl(A[pivot][i])) pivot = j;

        swap(A[i], A[pivot]);
        swap(b[i], b[pivot]);

        if (fabsl(A[i][i]) < 1e-12) {
            cerr << "Error: Singular matrix.\n";
            exit(1);
        }

        for (int j = i + 1; j < n; j++) {
            long double factor = A[j][i] / A[i][i];
            for (int k = i; k < n; k++) A[j][k] -= factor * A[i][k];
            b[j] -= factor * b[i];
        }
    }

    vector<long double> x(n);
    for (int i = n - 1; i >= 0; i--) {
        long double sum = b[i];
        for (int j = i + 1; j < n; j++) sum -= A[i][j] * x[j];
        x[i] = sum / A[i][i];
    }
    return x;
}

// ===================== Main Processing =====================
int main() {
    // ---------------- SAMPLE TEST CASE ----------------
    {
        int n = 4, k = 3; // from JSON keys
        vector<string> jsonKeys = {"1", "2", "3", "6"};
        vector<int> bases = {10, 2, 10, 4};
        vector<string> values = {"4", "111", "12", "213"};

        vector<pair<long double, long double>> points;

        // Decode points
        for (int i = 0; i < jsonKeys.size(); i++) {
            long double yi;
            if (!decodeValue(values[i], bases[i], yi)) {
                cout << "Wrong Data Set Points for TestCase - 1: key=" 
                     << jsonKeys[i] << " (decode error)" << endl;
                continue;
            }
            long double xi = stoll(jsonKeys[i]);
            points.push_back({xi, yi});
        }

        // Build system for first k points
        vector<vector<long double>> A(k, vector<long double>(k));
        vector<long double> b(k);
        for (int i = 0; i < k; i++) {
            long double xi = points[i].first;
            long double yi = points[i].second;
            b[i] = yi;

            long double power = 1;
            for (int j = 0; j < k; j++) {
                A[i][j] = power;
                power *= xi;
            }
        }

        vector<long double> coeffs = solveSystem(A, b);

        cout << "Output for TestCase - 1: c = " << coeffs[0] << endl;

        cout << "Wrong Data Set Points for TestCase - 1:" << endl;
        for (int i = k; i < points.size(); i++) {
            long double xi = points[i].first;
            long double yi = points[i].second;
            long double val = 0, power = 1;
            for (int j = 0; j < coeffs.size(); j++) {
                val += coeffs[j] * power;
                power *= xi;
            }
            if (fabsl(val - yi) > 1e-6) {
                cout << "x=" << xi << ", y=" << yi << endl;
            }
        }
    }

    // ---------------- SECOND TEST CASE ----------------
    {
        int n = 10, k = 7; // from JSON keys
        vector<string> jsonKeys = {"1","2","3","4","5","6","7","8","9","10"};
        vector<int> bases = {6,15,15,16,8,3,3,6,12,7};
        vector<string> values = {
            "13444211440455345511",
            "aed7015a346d635",
            "6aeeb69631c227c",
            "e1b5e05623d881f",
            "316034514573652620673",
            "2122212201122002221120200210011020220200",
            "20120221122211000100210021102001201112121",
            "20220554335330240002224253",
            "45153788322a1255483",
            "1101613130313526312514143"
        };

        vector<pair<long double, long double>> points;

        for (int i = 0; i < jsonKeys.size(); i++) {
            long double yi;
            if (!decodeValue(values[i], bases[i], yi)) {
                cout << "Wrong Data Set Points for TestCase - 2: key="
                     << jsonKeys[i] << " (decode error)" << endl;
                continue;
            }
            long double xi = stoll(jsonKeys[i]);
            points.push_back({xi, yi});
        }

        // Build system for first k points
        vector<vector<long double>> A(k, vector<long double>(k));
        vector<long double> b(k);
        for (int i = 0; i < k; i++) {
            long double xi = points[i].first;
            long double yi = points[i].second;
            b[i] = yi;

            long double power = 1;
            for (int j = 0; j < k; j++) {
                A[i][j] = power;
                power *= xi;
            }
        }

        vector<long double> coeffs = solveSystem(A, b);

        cout << "Output for TestCase - 2: c = " << coeffs[0] << endl;

        cout << "Wrong Data Set Points for TestCase - 2:" << endl;
        for (int i = k; i < points.size(); i++) {
            long double xi = points[i].first;
            long double yi = points[i].second;
            long double val = 0, power = 1;
            for (int j = 0; j < coeffs.size(); j++) {
                val += coeffs[j] * power;
                power *= xi;
            }
            if (fabsl(val - yi) > 1e-6) {
                cout << "x=" << xi << ", y=" << yi << endl;
            }
        }
    }

    return 0;
}
