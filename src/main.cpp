#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <cstdlib>
#include <ctime>

// ----- Global storage -----
std::vector<std::vector<double>> all_eigenvalues;
std::vector<std::vector<double>> all_iprs;

// ----- Function Declarations -----
std::vector<double> generate_masses(int N, double Delta);
std::vector<std::vector<double>> build_dynamical_matrix(const std::vector<double>& masses);
void diagonalize(const std::vector<std::vector<double>>& D, std::vector<double>& eigenvalues, std::vector<std::vector<double>>& eigenvectors);
void compute_ipr(const std::vector<std::vector<double>>& eigenvectors);
void accumulate_statistics(const std::vector<double>& eigenvalues);
void output_results();

// ----- Main -----
int main() {
    std::srand(std::time(nullptr));

    int N = 10;
    int num_realizations = 100;   // Number of disorder realizations
    double Delta = 0.2;           // Disorder strength

    for (int realization = 0; realization < num_realizations; realization++) {
        std::vector<double> masses = generate_masses(N, Delta);
        auto D = build_dynamical_matrix(masses);

        std::vector<double> eigenvalues(N);
        std::vector<std::vector<double>> eigenvectors(N, std::vector<double>(N, 0.0));

        diagonalize(D, eigenvalues, eigenvectors);
        compute_ipr(eigenvectors);
        accumulate_statistics(eigenvalues);
    }

    output_results();

    return 0;
}

// ----- Function Definitions -----

// Generate masses with disorder
std::vector<double> generate_masses(int N, double Delta) {
    std::vector<double> masses(N);
    double m0 = 1.0;

    for (int i = 0; i < N; i++) {
        double rand_factor = ((double)rand() / RAND_MAX - 0.5) * 2.0 * Delta;
        masses[i] = m0 + rand_factor;
    }
    return masses;
}

// Build dynamical matrix
std::vector<std::vector<double>> build_dynamical_matrix(const std::vector<double>& masses) {
    int N = masses.size();
    double K = 1.0;
    std::vector<std::vector<double>> D(N, std::vector<double>(N, 0.0));

    for (int j = 0; j < N; j++) {
        double Kj = (j < N-1) ? K : 0.0;
        double Kj_prev = (j > 0) ? K : 0.0;

        D[j][j] = (Kj + Kj_prev) / masses[j];

        if (j < N-1) {
            D[j][j+1] = -K / std::sqrt(masses[j] * masses[j+1]);
            D[j+1][j] = D[j][j+1];
        }
    }
    return D;
}

// Jacobi diagonalization
void diagonalize(const std::vector<std::vector<double>>& D_input, std::vector<double>& eigenvalues, std::vector<std::vector<double>>& eigenvectors) {
    int N = D_input.size();
    std::vector<std::vector<double>> A = D_input;

    // Initialize eigenvectors as identity
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            eigenvectors[i][j] = (i == j) ? 1.0 : 0.0;

    const int max_iterations = 100;
    const double tolerance = 1e-10;

    for (int iter = 0; iter < max_iterations; iter++) {
        int p = 0, q = 1;
        double max_val = std::abs(A[p][q]);

        for (int i = 0; i < N; i++)
            for (int j = i+1; j < N; j++)
                if (std::abs(A[i][j]) > max_val) {
                    max_val = std::abs(A[i][j]);
                    p = i;
                    q = j;
                }

        if (max_val < tolerance) break;

        double theta = 0.5 * std::atan2(2*A[p][q], A[q][q] - A[p][p]);
        double c = std::cos(theta);
        double s = std::sin(theta);

        for (int i = 0; i < N; i++) {
            if (i != p && i != q) {
                double Aip = A[i][p];
                double Aiq = A[i][q];
                A[i][p] = c*Aip - s*Aiq;
                A[p][i] = A[i][p];
                A[i][q] = c*Aiq + s*Aip;
                A[q][i] = A[i][q];
            }
        }

        double App = A[p][p];
        double Aqq = A[q][q];
        double Apq = A[p][q];

        A[p][p] = c*c*App - 2*s*c*Apq + s*s*Aqq;
        A[q][q] = s*s*App + 2*s*c*Apq + c*c*Aqq;
        A[p][q] = A[q][p] = 0.0;

        for (int i = 0; i < N; i++) {
            double vip = eigenvectors[i][p];
            double viq = eigenvectors[i][q];
            eigenvectors[i][p] = c*vip - s*viq;
            eigenvectors[i][q] = s*vip + c*viq;
        }
    }

    for (int i = 0; i < N; i++)
        eigenvalues[i] = A[i][i];
}

// Compute IPR for one set of eigenvectors
void compute_ipr(const std::vector<std::vector<double>>& eigenvectors) {
    int N = eigenvectors.size();
    std::vector<double> ipr(N, 0.0);

    for (int mode = 0; mode < N; mode++) {
        double numerator = 0.0;
        double denominator = 0.0;

        for (int j = 0; j < N; j++) {
            numerator += std::pow(eigenvectors[j][mode], 4);
            denominator += std::pow(eigenvectors[j][mode], 2);
        }

        ipr[mode] = numerator / (denominator * denominator);
    }

    all_iprs.push_back(ipr);
}

// Accumulate eigenvalues
void accumulate_statistics(const std::vector<double>& eigenvalues) {
    all_eigenvalues.push_back(eigenvalues);
}

// Save results to CSV
void output_results() {
    std::ofstream eig_file("results/eigenvalues.csv");
    for (const auto& ev_set : all_eigenvalues) {
        for (size_t i = 0; i < ev_set.size(); i++) {
            eig_file << ev_set[i];
            if (i < ev_set.size()-1) eig_file << ",";
        }
        eig_file << "\n";
    }
    eig_file.close();

    std::ofstream ipr_file("results/ipr.csv");
    for (const auto& ipr_set : all_iprs) {
        for (size_t i = 0; i < ipr_set.size(); i++) {
            ipr_file << ipr_set[i];
            if (i < ipr_set.size()-1) ipr_file << ",";
        }
        ipr_file << "\n";
    }
    ipr_file.close();

    std::cout << "Results saved to 'results/' folder.\n";
}
