#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>
#include <math.h>
#include <inttypes.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "extraction.h"
#include "functions.h"

#ifdef _WIN32
#define popen  _popen
#define pclose _pclose
#endif

#ifndef N_MAX
#define N_MAX 10000000L
#endif
#define M 3000
#define E_MIN 0.0      //MeV
#define E_MAX 10.0     //MeV
#define X_SOURCE 0.0
#define Y_SOURCE 45.0
#define D 1E-7         //décale le neutron au delà de la frontière

double Egrille[M + 1];
double F[M + 1];

Isotope iso[NB_ISO];
Materiau mat[NB_MAT];

//spectre a la cible : estimateur longueur de trace dans le disque r < RAYON_INT
//le cercle RAYON_INT est une coupure, donc un segment est entierement dedans ou dehors
static void score_spectre(const Neutron *n, double l, double *P_hist)
{
    double xm = n->x + 0.5*l*n->u;
    double ym = n->y + 0.5*l*n->v;
    if (xm*xm + ym*ym >= RAYON_INT*RAYON_INT) return;
    int b = bin_spectre(n->E);
    if (b >= 0) P_hist[b] += n->W * l;
}

//temps réel écoulé (clock() additionne le temps de tous les threads)
static double chrono(void)
{
#ifdef _OPENMP
    return omp_get_wtime();
#else
    return (double) clock() / CLOCKS_PER_SEC;
#endif
}

int main(int argc, char **argv)
{
    r_sphere_ext = (argc > 1) ? atof(argv[1]) : 0.0;
    int analogue = (argc > 2);   //./mc 15 a  -> toutes les importances à 1
    if (analogue) {
        for (int k = 0; k < NB_COUCHES + 2; k++) 
            imp_couche[k] = 1.0;
    }

    uint64_t graine = (uint64_t) time(NULL);
    init_materiaux(mat);
    if (charge_tout(iso))
        return 1;
    if (charge_activation())
        return 1;

    double dE = (E_MAX - E_MIN) / M;
    Egrille[0] = E_MIN;
    F[0] = 0.0;
    for (int i = 0; i < M; i++) {
        Egrille[i+1] = E_MIN + (i+1)*dE;
        F[i+1] = F[i] + (xi(Egrille[i+1]) + xi(Egrille[i]))/2 * dE;
    }
    double norme = F[M];
    for (int i = 0; i <= M; i++)
        F[i] /= norme;

    long n_touche = 0;
    long n_target = 0;
    long n_th = 0;
    long n_epi = 0;
    long n_rap = 0;
    double t0 = chrono();
    double S1 = 0.0, S2 = 0.0;
    double T1 = 0.0, T2 = 0.0;
    double A1[NB_ACT*NB_FE] = {0};   //profil d'activation, case k*NB_FE + b
    double A2[NB_ACT*NB_FE] = {0};
    double P1[NB_SP] = {0};   //spectre a la cible : longueur de trace par bin d'energie
    double P2[NB_SP] = {0};

#ifdef _OPENMP
    #pragma omp parallel reduction(+:n_touche, n_target, n_th, n_epi, n_rap, S1, S2, T1, T2, A1[:NB_ACT*NB_FE], A2[:NB_ACT*NB_FE], P1[:NB_SP], P2[:NB_SP])
#endif
    {
#ifdef _OPENMP
        unif_init(graine + 0x9E3779B97F4A7C15ULL * (uint64_t) omp_get_thread_num());
        #pragma omp for schedule(dynamic, 1000)
#else
        unif_init(graine);
#endif
        for (long i = 0; i < N_MAX; i++) {
            Neutron pile[TAILLE_PILE];
            double theta = 2*M_PI*unif();
            int n_pile = 0;
            pile[n_pile].u = cos(theta);
            pile[n_pile].v = sin(theta);   //recalculés seulement après une diffusion
            pile[n_pile].E = interpolate(unif(), F, Egrille, M+1) * 1e6;   //MeV -> eV
            pile[n_pile].x = X_SOURCE;
            pile[n_pile].y = Y_SOURCE;
            pile[n_pile].W = 1.0;
            pile[n_pile].I = importance(X_SOURCE, Y_SOURCE);
            n_pile++;

            //sections efficaces du dernier calcul : réutilisées tant que E et le matériau ne changent pas
            int mat_cache = -1;
            double E_cache = -1.0;
            double Sigma_t = 0.0;
            double Sigma_iso[NB_ISO][5];
            double S_hist = 0.0;
            double T_target = 0.0;
            double A_hist[NB_ACT*NB_FE] = {0};
            double P_hist[NB_SP] = {0};
            int touche = 0;

            while (n_pile > 0) {
                Neutron n = pile[--n_pile];
                double tau = -log(unif());   //chaque neutron dépilé tire son propre vol
                int j = region(n.x, n.y);
                int j_avant = j;
                int c = couche(n.x, n.y);

                while (j != R_SORTIE) {
                    if (j == R_CIBLE && !touche) {
                        touche = 1;
                        n_touche++;
                    }
                    else if (j == R_DETECTEUR && j_avant != R_DETECTEUR) {
                        double e = eps(n.E, &n_th, &n_epi, &n_rap);
                        S_hist += n.W*e;
                        n.W *= 1.0 - e;
                    }

                    double d = prochaine_coupure(n.x, n.y, n.u, n.v);
                    int id_mat = mat_de_region[j];

                    if (id_mat < 0) {   //vide ou détecteur : pas d'interaction
                        score_spectre(&n, d, P_hist);
                        n.x += (d+D)*n.u;
                        n.y += (d+D)*n.v;
                        j_avant = j;
                        j = region(n.x, n.y);

                        if (!changer_importance(&n, pile, &n_pile))
                            break;   //tué par la roulette
                        continue;
                    }

                    if (id_mat != mat_cache || n.E != E_cache) {
                        Sigma_t = Sigma_init(n.E, &mat[id_mat], iso, Sigma_iso);
                        mat_cache = id_mat;
                        E_cache = n.E;
                    }

                    double s = tau/Sigma_t;

                    score_spectre(&n, (d < s) ? d : s, P_hist);

                    //tache c : estimateur longueur de trace dans le fer
                    //les bords des tranches sont des coupures, le segment reste dans une tranche
                    if (id_mat == MAT_FE) {
                        double l = (d < s) ? d : s;
                        int b = (int)((n.x + 0.5*l*n.u - FE_X0) / DX_FE);
                        if (b >= 0 && b < NB_FE) {
                            int bE = case_lnE(n.E);
                            for (int k = 0; k < NB_ACT; k++)
                                A_hist[k*NB_FE + b] += n.W * l * N_act[k]
                                                       * sigma_interp_b(&act[k], n.E, bE) * BARN;
                        }
                    }
                    if (d < s) {
                        tau -= Sigma_t*d;
                        n.x += (d+D)*n.u;
                        n.y += (d+D)*n.v;
                        j_avant = j;
                        j = region(n.x, n.y);

                        if (!changer_importance(&n, pile, &n_pile))
                            break;   //tué par la roulette
                        continue;
                    }

                    n.x += s*n.u;
                    n.y += s*n.v;
                    tau = -log(unif());

                    int id_iso = interaction_iso(unif(), Sigma_t, Sigma_iso);
                    if (id_iso < 0) {
                        fprintf(stderr, "interaction_iso : aucun isotope tiré (E = %g eV)\n", n.E);
                        exit(1);   //pas de return dans une zone parallèle
                    }

                    int interraction = type_inter(unif(), Sigma_iso[id_iso]);
                    if (interraction < 0) {
                        fprintf(stderr, "type_inter : aucune réaction tirée (E = %g eV)\n", n.E);
                        exit(1);
                    }

                    if (interraction == 0 || interraction == 2) {
                        double A  = masse_iso[id_iso]/M_NEUTRON;
                        double Ex = (interraction == 2) ? Ex_iso[id_iso] : 0.0;
                        diffusion_inelastique(A, Ex, &n.E, &theta);
                        n.u = cos(theta);
                        n.v = sin(theta);
                        j_avant = j;
                        continue;
                    }

                    if (interraction == 1 && j == R_CIBLE)
                        T_target += n.W;

                    j_avant = j;
                    break;   //capture ou (n,alpha) : ce neutron est fini, on passe au suivant
                }
            }

            S1 += S_hist;
            S2 += S_hist*S_hist;
            T1 += T_target;
            T2 += T_target*T_target;
            for (int q = 0; q < NB_ACT*NB_FE; q++) {
                A1[q] += A_hist[q];
                A2[q] += A_hist[q]*A_hist[q];
            }
            for (int q = 0; q < NB_SP; q++) {
                P1[q] += P_hist[q];
                P2[q] += P_hist[q]*P_hist[q];
            }
        }
    }

    double t = chrono() - t0;
    long N = N_MAX;
    double z = T1/N;
    double s2_z = (double)N/(N-1)*(T2/N - z*z);
    double eps_z = sqrt(s2_z)/(z*sqrt(N));
    double C = S1/N;
    double s_2 = (double)N/(N-1)*(S2/N - C*C);
    double eps_r = sqrt(s_2)/(C*sqrt(N));

    printf("rayon sphère = %fcm\n", r_sphere_ext);
    printf("Proba target : %f, eps_r = %f\n", z, eps_z);
    printf("C = %e, eps_r = %f\n", C, eps_r);
    printf("n_th = %ld, n_epi = %ld, n_rap = %ld\n", n_th, n_epi, n_rap);
    printf("%fs\n", t);

    printf("CSV,%s,%g,%.6e,%.6e,%.6e,%.6e,%ld,%ld,%ld,%.3f,%" PRIu64 "\n",
       analogue ? "analogue" : "split", r_sphere_ext,
       z, eps_z, C, eps_r, n_th, n_epi, n_rap, t, graine);

    //profil d'activation : taux par neutron source et par cm de profondeur
    //(integre sur |y| <= 20 cm), ajoute a la fin de profils_fe.csv
    FILE *fp = fopen("profils_fe.csv", "a");
    if (fp != NULL) {
        fseek(fp, 0, SEEK_END);
        if (ftell(fp) == 0)
            fprintf(fp, "mode,r,graine,N,reaction,produit,tranche,x_milieu,taux_par_cm,eps_r\n");
        for (int k = 0; k < NB_ACT; k++) {
            for (int b = 0; b < NB_FE; b++) {
                int q = k*NB_FE + b;
                double m_a = A1[q]/N;
                double s2_a = (double)N/(N-1)*(A2[q]/N - m_a*m_a);
                double e_a = (m_a > 0.0) ? sqrt(s2_a)/(m_a*sqrt(N)) : 0.0;
                fprintf(fp, "%s,%g,%" PRIu64 ",%ld,%s,%s,%d,%.3f,%.6e,%.6e\n",
                        analogue ? "analogue" : "split", r_sphere_ext, graine, N,
                        noms_act[k], produit_act[k], b, FE_X0 + (b + 0.5)*DX_FE,
                        m_a/DX_FE, e_a);
            }
        }
        fclose(fp);
    }

    //spectre a la position de la cible : flux moyen dans le disque r < RAYON_INT,
    //par neutron source et par unite de lethargie (E*phi(E)), ajoute a spectre_cible.csv
    FILE *fs = fopen("spectre_cible.csv", "a");
    if (fs != NULL) {
        fseek(fs, 0, SEEK_END);
        if (ftell(fs) == 0)
            fprintf(fs, "mode,r,graine,N,bin,E_bas,E_haut,E_milieu,flux_par_lethargie,eps_r\n");
        double aire = M_PI*RAYON_INT*RAYON_INT;
        double du = log(10.0)/SP_PAR_DEC;
        for (int b = 0; b < NB_SP; b++) {
            double m_p = P1[b]/N;
            double s2_p = (double)N/(N-1)*(P2[b]/N - m_p*m_p);
            double e_p = (m_p > 0.0) ? sqrt(s2_p)/(m_p*sqrt(N)) : 0.0;
            double e0 = pow(10.0, SP_LGE_MIN + (double)b/SP_PAR_DEC);
            double e1 = pow(10.0, SP_LGE_MIN + (double)(b + 1)/SP_PAR_DEC);
            fprintf(fs, "%s,%g,%" PRIu64 ",%ld,%d,%.4e,%.4e,%.4e,%.6e,%.6e\n",
                    analogue ? "analogue" : "split", r_sphere_ext, graine, N,
                    b, e0, e1, sqrt(e0*e1), m_p/(aire*du), e_p);
        }
        fclose(fs);
    }

    //resume a l'ecran : premiere et derniere tranche
    for (int k = 0; k < NB_ACT; k++) {
        int q0 = k*NB_FE, q1 = k*NB_FE + NB_FE - 1;
        double a0 = A1[q0]/N, a1 = A1[q1]/N;
        double e1 = (a1 > 0.0) ? sqrt((double)N/(N-1)*(A2[q1]/N - a1*a1))/(a1*sqrt(N)) : 0.0;
        printf("%s -> %s : %.3e /cm a x = %.2f, %.3e /cm a x = %.2f (eps_r = %.3f)\n",
               noms_act[k], produit_act[k], a0/DX_FE, FE_X0 + 0.5*DX_FE,
               a1/DX_FE, FE_X1 - 0.5*DX_FE, e1);
    }

    libere_tout(iso);
    libere_activation();
    return 0;
}

/*Résultats :
a) sans sphère : proba = 0.001754
    rayon 3.5cm : prona = 0.005440
    r = 6cm : 0.006207
    r = 8.5cm : 0.004442
    r = 15 : Proba target : 0.001010
    */