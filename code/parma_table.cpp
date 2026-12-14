// Tabela de taxas de dose do PARMA 4.19 em funcao de (W, Rc, profundidade, g).
// Deve ser executado dentro da pasta do PARMA (le "input/" e "dcc/").
//
// Uso: parma_table.exe <W> <arquivo_saida.bin>
// Saida: registros binarios float64, um por (Rc, d):
//   Rc, d, e para cada grandeza (ICRP116, Air-pGy, h10ICRP):
//   proton, ions(He-Ni), mu+, mu-, e-, e+, foton, neutron[g_0..g_{NG-1}]
// Unidades: nSv/h (ICRP116, h10ICRP) e nGy/h (Air-pGy).
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

double getSpecCpp(int, double, double, double, double, double);
double get511fluxCpp(double, double, double);

const int nebin = 140;
const int npart = 33;
const int ie511 = 78;
const int NQ = 3;
const char* QNAME[NQ] = {"ICRP116", "Air-pGy", "h10ICRP"};

const double RC_MIN = 0.0, RC_STEP = 0.25;
const int NRC = 81;
const double D_MIN = 600.0, D_STEP = 5.0;
const int ND = 93;
// g = 10 corresponde a atmosfera livre (sem efeito do solo).
const int NG = 24;
const double GVAL[NG] = {0.0,  0.01, 0.02, 0.03, 0.04, 0.05, 0.065, 0.08, 0.10, 0.12, 0.14, 0.16,
                         0.18, 0.20, 0.225, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60, 0.80, 1.0, 10.0};

// grupo de saida de cada particula: 0 proton, 1 ions, 2 mu+, 3 mu-, 4 e-, 5 e+, 6 foton
int groupOf(int ip) {
    if (ip == 1) return 0;
    if (ip >= 2 && ip <= 28) return 1;
    if (ip == 29) return 2;
    if (ip == 30) return 3;
    if (ip == 31) return 4;
    if (ip == 32) return 5;
    return 6;
}

int main(int argc, char** argv) {
    if (argc < 3) {
        cout << "uso: parma_table <W> <saida.bin>\n";
        return 1;
    }
    const double s = atof(argv[1]);
    static double emid[nebin + 1], ewid[nebin + 1];
    static double dcc[NQ][npart + 1][nebin + 1];

    for (int q = 0; q < NQ; q++) {
        ifstream f(string("dcc/") + QNAME[q] + ".inp");
        if (!f) {
            cout << "nao abriu dcc/" << QNAME[q] << ".inp\n";
            return 1;
        }
        string str;
        getline(f, str);
        getline(f, str);
        for (int ie = 1; ie <= nebin; ie++) {
            getline(f, str);
            istringstream ss(str);
            ss >> emid[ie] >> ewid[ie];
            for (int ip = 0; ip <= npart; ip++) ss >> dcc[q][ip][ie];
        }
    }

    FILE* out = fopen(argv[2], "wb");
    if (!out) {
        cout << "nao abriu a saida\n";
        return 1;
    }
    const double unit = 3.6;  // pSv/s -> nSv/h
    const int nrec = 2 + NQ * (7 + NG);
    vector<double> rec(nrec);

    for (int ir = 0; ir < NRC; ir++) {
        const double r = RC_MIN + ir * RC_STEP;
        for (int id = 0; id < ND; id++) {
            const double d = D_MIN + id * D_STEP;
            for (int i = 0; i < nrec; i++) rec[i] = 0.0;
            rec[0] = r;
            rec[1] = d;
            for (int ie = 1; ie <= nebin; ie++) {
                const double e = emid[ie];
                for (int ip = 1; ip <= npart; ip++) {
                    double fl = getSpecCpp(ip, s, r, d, e, 10.0);
                    if (ip == npart && ie == ie511) fl += get511fluxCpp(s, r, d) / ewid[ie];
                    const int grp = groupOf(ip);
                    for (int q = 0; q < NQ; q++)
                        rec[2 + q * (7 + NG) + grp] += fl * dcc[q][ip][ie] * ewid[ie] * unit;
                }
                for (int ig = 0; ig < NG; ig++) {
                    const double fl = getSpecCpp(0, s, r, d, e, GVAL[ig]);
                    for (int q = 0; q < NQ; q++)
                        rec[2 + q * (7 + NG) + 7 + ig] += fl * dcc[q][0][ie] * ewid[ie] * unit;
                }
            }
            fwrite(rec.data(), sizeof(double), nrec, out);
        }
    }
    fclose(out);
    cout << "W=" << s << " ok: " << NRC * ND << " registros de " << nrec << " valores\n";
    return 0;
}
