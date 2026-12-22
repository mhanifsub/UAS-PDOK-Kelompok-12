#include <stdio.h>
#include <math.h>

#define MAX_STEPS 1000

// Fungsi PDB Model Logistik Akumulasi Karbon: dC/dt = r * C * (1 - C/K)
double dCdt(double C, double r, double K) {
    return r * C * (1.0 - (C / K));
}

// 1. Metode Runge-Kutta Orde 4 (RK4)
void solve_rk4(double t[], double C[], int n, double dt, double r, double K) {
    for (int i = 0; i < n; i++) {
        double k1 = dt * dCdt(C[i], r, K);
        double k2 = dt * dCdt(C[i] + 0.5 * k1, r, K);
        double k3 = dt * dCdt(C[i] + 0.5 * k2, r, K);
        double k4 = dt * dCdt(C[i] + k3, r, K);
        
        C[i + 1] = C[i] + (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0;
        t[i + 1] = t[i] + dt;
    }
}

// 2. Metode Trapezoidal untuk Integrasi Kumulatif Stok Karbon
double trapezoidal_integral(double C[], int n, double dt) {
    double sum = 0.5 * (C[0] + C[n]);
    for (int i = 1; i < n; i++) {
        sum += C[i];
    }
    return sum * dt;
}

// Solusi Analitik Logistik untuk Metode Bisection
double analitik_logistik(double t, double C0, double r, double K) {
    return K / (1.0 + ((K - C0) / C0) * exp(-r * t));
}

// 3. Metode Bisection untuk Mencari Tahun Tercapainya Target Karbon
double bisection_target(double target, double C0, double r, double K, double t_max) {
    double a = 0.0, b = t_max, mid;
    double tol = 1e-4;
    
    if (analitik_logistik(b, C0, r, K) < target) {
        return -1.0; // Target tidak tercapai dalam rentang simulasi
    }
    
    while ((b - a) >= tol) {
        mid = (a + b) / 2.0;
        double f_mid = analitik_logistik(mid, C0, r, K) - target;
        if (fabs(f_mid) < tol) break;
        if ((analitik_logistik(a, C0, r, K) - target) * f_mid < 0)
            b = mid;
        else
            a = mid;
    }
    return (a + b) / 2.0;
}

int main() {
    int pilihan, n;
    double C0, r, K, T, dt;
    double t[MAX_STEPS], C[MAX_STEPS];

    printf("==================================================\n");
    printf("  SIMULASI NUMERIK BLUE CARBON (LAMUN & MANGROVE) \n");
    printf("==================================================\n");
    printf("Pilih Ekosistem:\n");
    printf("1. Ekosistem Mangrove (Parameter Default)\n");
    printf("2. Ekosistem Lamun / Seagrass (Parameter Default)\n");
    printf("3. Input Parameter Manual\n");
    printf("Pilihan (1-3): ");
    scanf("%d", &pilihan);

    if (pilihan == 1) {
        // Nilai ilustrasi tipikal ekosistem mangrove
        C0 = 20.0; r = 0.12; K = 350.0; T = 50.0; dt = 1.0;
        printf("\n[Mode Mangrove] C0=%.1f ton C/ha, r=%.2f/thn, K=%.1f ton C/ha\n", C0, r, K);
    } else if (pilihan == 2) {
        // Nilai ilustrasi tipikal ekosistem lamun
        C0 = 10.0; r = 0.08; K = 140.0; T = 50.0; dt = 1.0;
        printf("\n[Mode Lamun] C0=%.1f ton C/ha, r=%.2f/thn, K=%.1f ton C/ha\n", C0, r, K);
    } else {
        printf("Masukkan Stok Karbon Awal C0 (ton C/ha): "); scanf("%lf", &C0);
        printf("Masukkan Laju Pertumbuhan r (1/tahun): "); scanf("%lf", &r);
        printf("Masukkan Kapasitas Maksimum K (ton C/ha): "); scanf("%lf", &K);
        printf("Masukkan Durasi Simulasi T (tahun): "); scanf("%lf", &T);
        printf("Masukkan Langkah Waktu dt (tahun): "); scanf("%lf", &dt);
    }

    n = (int)(T / dt);
    if (n >= MAX_STEPS) n = MAX_STEPS - 1;

    t[0] = 0.0;
    C[0] = C0;

    // Eksekusi RK4
    solve_rk4(t, C, n, dt, r, K);

    // Simpan ke CSV dan tampilkan ringkasan
    FILE *fp = fopen("hasil_bluecarbon.csv", "w");
    fprintf(fp, "Tahun,Stok_Karbon_tonC_ha,Galat_Analitik\n");

    printf("\n%-8s | %-20s | %-15s\n", "Tahun", "Stok Karbon (RK4)", "Galat Relatif");
    printf("--------------------------------------------------\n");
    for (int i = 0; i <= n; i++) {
        double exact = analitik_logistik(t[i], C0, r, K);
        double galat = fabs((exact - C[i]) / exact) * 100.0;
        fprintf(fp, "%.2f,%.4f,%.6f\n", t[i], C[i], galat);
        if (i % 5 == 0 || i == n) {
            printf("%-8.1f | %-20.4f | %-14.6f%%\n", t[i], C[i], galat);
        }
    }
    fclose(fp);

    // Eksekusi Integrasi Trapezoidal
    double total_integral = trapezoidal_integral(C, n, dt);
    
    // Eksekusi Bisection (Target 80% dari K)
    double target = 0.8 * K;
    double tahun_target = bisection_target(target, C0, r, K, T);

    printf("\n--- RINGKASAN ANALISIS NUMERIK ---\n");
    printf("1. Total Kumulatif Karbon (Trapezoidal) : %.2f ton C.tahun/ha\n", total_integral);
    if (tahun_target > 0)
        printf("2. Estimasi Tercapai 80%% K (%.1f ton C/ha): Tahun ke-%.2f (Bisection)\n", target, tahun_target);
    else
        printf("2. Target 80%% K belum tercapai dalam %.1f tahun simulasi.\n", T);
    printf("3. Data lengkap telah diekspor ke 'hasil_bluecarbon.csv'\n");

    return 0;
}