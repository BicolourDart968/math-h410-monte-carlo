#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>

#define M_NEUTRON 1.00866491588   //[u]

double xi(double E) {
    return 13.287 * pow(E, 1.05) * exp(-E/0.28);
}


//return the y value interpolated with f(x) = y
double interpolate(double x, const double *tab_x, const double *tab_y, int size) {
    if (size <= 0) 
        return 0.0;
    if (size == 1 || x <= tab_x[0]) 
        return tab_y[0];
    if (x >= tab_x[size - 1]) 
        return tab_y[size - 1];

    int lo = 0;
    int hi = size - 1;

    while ((hi - lo) > 1) {
        int mid = lo + (hi - lo) / 2;
        if (tab_x[mid] <= x)
            lo = mid;
        else
            hi = mid;
    }

    double dx = tab_x[hi] - tab_x[lo];
    if (dx == 0.0) return tab_y[lo]; // Sécurité division par zéro

    double p = (tab_y[hi] - tab_y[lo]) / dx;
    return tab_y[lo] + p * (x - tab_x[lo]);
}

double sigma_interp(const Table *T, double energie)
{
    return interpolate(energie, T->E, T->sigma, T->n);
}

#define DEMI_CAVITE  40.0   //cavite 80 x 80
#define EP_CD        0.1    //1 mm
#define EXT_PE       50.0   //40 + 10 cm de PE, ligne rouge
#define DEMI_RECESS  5.0    //renfoncement de la source : 10 cm de large
#define DEMI_PORTE   20.0   //porte : y de -20 a +20

#define FE_X0        45.0   //40 -> 45 : 5 cm de PE, 45 -> 55 : 10 cm de fer
#define FE_X1        55.0
#define X_DET        60.0   //detecteur a 5 cm apres le fer
#define RAYON_DET    1.0    //cylindre de 2 cm de diametre
#define X_BOITE      80.0   //bord droit de la boite rouge, non cote
#define RAYON_INT    1.25   //sphere creuse : diametre interieur 2.5 cm
#define RAYON_CIBLE  0.05    //a justifier

//spectre a la position de la cible : flux dans le disque r < RAYON_INT
#define SP_PAR_DEC   10                      //bins par decade
#define SP_LGE_MIN   (-5)                    //log10(1e-5 eV)
#define SP_LGE_MAX   7                       //log10(1e7 eV)
#define NB_SP        ((SP_LGE_MAX - SP_LGE_MIN) * SP_PAR_DEC)

static int bin_spectre(double E)
{
    int b = (int)floor((log10(E) - SP_LGE_MIN) * SP_PAR_DEC);
    return (b >= 0 && b < NB_SP) ? b : -1;
}

#define NB_FE        20     //tranches du profil d'activation dans le fer
#define DX_FE        ((FE_X1 - FE_X0) / NB_FE)

enum { R_VIDE, R_PE_BORE, R_CD, R_FE, R_SPHERE, R_CIBLE, R_DETECTEUR, R_SORTIE };

double r_sphere_ext = 0.0;  //rayon exterieur de la sphere en place, 0 = aucune

int region(double x, double y)
{
    double ax = fabs(x), ay = fabs(y);

    //lignes rouges : carre de 100 cm de cote + boite a droite de la porte
    int dans_carre = (ax <= EXT_PE && ay <= EXT_PE);
    int dans_boite = (x > EXT_PE && x <= X_BOITE && ay <= DEMI_PORTE);
    if (!dans_carre && !dans_boite) return R_SORTIE;

    double r2 = x * x + y * y;
    double dx = x - X_DET;

    if (dx * dx + y * y <= RAYON_DET * RAYON_DET) return R_DETECTEUR;
    if (r2 <= RAYON_CIBLE * RAYON_CIBLE) return R_CIBLE;
    if (r_sphere_ext > 0.0 && r2 >= RAYON_INT * RAYON_INT
        && r2 <= r_sphere_ext * r_sphere_ext) return R_SPHERE;

    if (x >= FE_X0 && x <= FE_X1 && ay <= DEMI_PORTE) return R_FE;

    //vide : cavite, renfoncement, et exterieur a droite du fer
    if (ax < DEMI_CAVITE && ay < DEMI_CAVITE) return R_VIDE;
    if (ax < DEMI_RECESS && y >= DEMI_CAVITE) return R_VIDE;
    if (x > FE_X1) return R_VIDE;

    //cadmium : 1 mm sur la face cote cavite
    if (ax <= DEMI_CAVITE + EP_CD && ay <= DEMI_CAVITE + EP_CD) return R_CD;
    if (ax <= DEMI_RECESS + EP_CD && y >= DEMI_CAVITE) return R_CD;

    return R_PE_BORE;
}

typedef struct {
    double x, y, u, v, E;
    double W;   //poids
    double I;   //importance de la zone actuelle
} Neutron;

#define TAILLE_PILE 1000
#define NB_COUCHES  7

static const double bord_couche[NB_COUCHES + 1] = {
    40.0, 42.5, 45.0, 47.0, 49.0, 51.0, 53.0, 55.0
};

//couche de la porte : 0..6, NB_COUCHES après le fer, -1 ailleurs
static int couche(double x, double y)
{
    if (fabs(y) > DEMI_PORTE || x < bord_couche[0]) return -1;
    for (int k = 0; k < NB_COUCHES; k++)
        if (x < bord_couche[k + 1]) return k;
    return NB_COUCHES;
}

//case 0 : hors porte, case k+1 : couche k, dernière case : après le fer
static double imp_couche[NB_COUCHES + 2] = {
    1.0, 1.0, 2.75, 8.85, 11.6, 15.3, 20.3, 27.2, 39.0
};

static double importance(double x, double y)
{
    return imp_couche[couche(x, y) + 1];
}

//region de chaque enum -> materiau (-1 = pas d'interaction)
static const int mat_de_region[] = {
    -1,            //R_VIDE
    MAT_PE_BORE,   //R_PE_BORE
    MAT_CD,        //R_CD
    MAT_FE,        //R_FE
    MAT_PE,        //R_SPHERE
    MAT_AU,        //R_CIBLE
    -1,            //R_DETECTEUR
    -1             //R_SORTIE
};

//droites qui apparaissent dans region()
static const double lig_x[] = {
    -EXT_PE, -(DEMI_CAVITE + EP_CD), -DEMI_CAVITE, -(DEMI_RECESS + EP_CD), -DEMI_RECESS,
    DEMI_RECESS, DEMI_RECESS + EP_CD, DEMI_CAVITE, DEMI_CAVITE + EP_CD,
    FE_X0, EXT_PE, FE_X1, X_BOITE
};
static const double lig_y[] = {
    -EXT_PE, -(DEMI_CAVITE + EP_CD), -DEMI_CAVITE, -DEMI_PORTE,
    DEMI_PORTE, DEMI_CAVITE, DEMI_CAVITE + EP_CD, EXT_PE
};

#define EPSILON_GEOM 1e-9

static double coupe_cercle(double cx, double cy, double R, double x, double y,
                           double ux, double uy, double d_min)
{
    double qx = x - cx, qy = y - cy;
    double b = qx * ux + qy * uy;
    double disc = b * b - (qx * qx + qy * qy - R * R);
    if (disc < 0.0) return d_min;

    disc = sqrt(disc);
    double t1 = -b - disc;
    if (t1 > EPSILON_GEOM && t1 < d_min) d_min = t1;

    double t2 = -b + disc;
    if (t2 > EPSILON_GEOM && t2 < d_min) d_min = t2;

    return d_min;
}

static double prochaine_coupure(double x, double y, double ux, double uy)
{
    double d = INFINITY;

    if (ux != 0.0) {
        double iux = 1.0/ux;   //une division au lieu de 40

        for (size_t i = 0; i < sizeof lig_x / sizeof *lig_x; i++) {
            double t = (lig_x[i] - x)*iux;
            if (t > EPSILON_GEOM && t < d) d = t;
        }

        //couches et tranches : seulement dans la bande de la porte
        //on y entre forcément par y = +-20, x = 40 ou x = 45, qui sont dans lig_x / lig_y
        if (fabs(y) <= DEMI_PORTE && x >= bord_couche[0] - 1.0 && x <= FE_X1 + 1.0) {

            for (int k = 0; k <= NB_COUCHES; k++) {
                double t = (bord_couche[k] - x)*iux;
                if (t > EPSILON_GEOM && t < d) d = t;
            }

            //prochain bord de tranche dans le fer, calculé directement
            if (x >= FE_X0 && x <= FE_X1) {
                int b = (int)((x - FE_X0)/DX_FE);
                double xb = FE_X0 + (b + (ux > 0.0))*DX_FE;
                double t = (xb - x)*iux;
                if (t <= EPSILON_GEOM) {   //neutron pile sur un bord : on prend le suivant
                    xb += (ux > 0.0) ? DX_FE : -DX_FE;
                    t = (xb - x)*iux;
                }
                //45 et 55 sont déjà dans lig_x, on ne garde que les bords intérieurs
                if (xb > FE_X0 && xb < FE_X1 && t > EPSILON_GEOM && t < d) d = t;
            }
        }
    }

    if (uy != 0.0) {
        double iuy = 1.0/uy;
        for (size_t i = 0; i < sizeof lig_y / sizeof *lig_y; i++) {
            double t = (lig_y[i] - y)*iuy;
            if (t > EPSILON_GEOM && t < d) d = t;
        }
    }

    d = coupe_cercle(0.0, 0.0, RAYON_CIBLE, x, y, ux, uy, d);
    d = coupe_cercle(0.0, 0.0, RAYON_INT, x, y, ux, uy, d);
    if (r_sphere_ext > 0.0)
        d = coupe_cercle(0.0, 0.0, r_sphere_ext, x, y, ux, uy, d);
    d = coupe_cercle(X_DET, 0.0, RAYON_DET, x, y, ux, uy, d);

    return d;
}

static uint64_t etat[4];

static uint64_t rotg(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }

static uint64_t splitmix64(uint64_t *x)
{
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

#ifdef _OPENMP
    #pragma omp threadprivate(etat)
#endif

    void unif_init(uint64_t graine)
    {
        for (int i = 0; i < 4; i++) etat[i] = splitmix64(&graine);
    }

static uint64_t suivant(void)
{
    uint64_t res = rotg(etat[1] * 5, 7) * 9;
    uint64_t t = etat[1] << 17;
    etat[2] ^= etat[0];
    etat[3] ^= etat[1];
    etat[1] ^= etat[2];
    etat[0] ^= etat[3];
    etat[2] ^= t;
    etat[3] = rotg(etat[3], 45);
    return res;
}

double unif(void)
{
    return ((suivant() >> 11) + 0.5) * (1.0 / 9007199254740992.0);   //2^53
}

static int changer_importance(Neutron *n, Neutron *pile, int *n_pile) {
    double I_new = importance(n->x, n->y);
    double m = I_new/n->I;
    n->I = I_new;

    if(m == 1)
        return 1;

    else if(m < 1) {
        double chi = unif();
        if(chi < m) {
            n->W *= 1/m;
            return 1;
        }

        return 0;
    }

    else {
        double W_new = n->W/m;
        n->W = W_new;

        int k = (int)m;
        if((m-k) > unif())
            k++;

        for(int i = 0; i < (k-1); i++) {
            if((*n_pile) >= TAILLE_PILE) {
                fprintf(stderr, "pile plein\n");
                exit(1);
            }
            pile[(*n_pile)++] = *n;
        }
        return 1;
    }
}

static int case_lnE(double E)
{
    int b = (int)((log(E) - LNE_MIN) / DLN);
    if (b < 0) b = 0;
    if (b > NH - 1) b = NH - 1;
    return b;
}

static double sigma_interp_b(const Table *T, double E, int b)
{
    int n = T->n;
    if (n == 0) return 0.0;
    if (E <= T->E[0]) return T->sigma[0];
    if (E >= T->E[n - 1]) return T->sigma[n - 1];

    int lo = T->h[b];
    int hi = T->h[b + 1] + 1;
    if (hi > n - 1) hi = n - 1;

    //arrondi de log() près d'un bord de case
    while (lo > 0 && T->E[lo] > E) lo--;
    while (hi < n - 1 && T->E[hi] <= E) hi++;

    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;
        if (T->E[mid] <= E) lo = mid;
        else hi = mid;
    }

    double dx = T->E[hi] - T->E[lo];
    if (dx == 0.0) return T->sigma[lo];
    return T->sigma[lo] + (T->sigma[hi] - T->sigma[lo]) * (E - T->E[lo]) / dx;
}

double Sigma_init(double E, const Materiau *m, const Isotope *iso, double Sig[NB_ISO][5])
{
    double Sigma_t = 0.0;
    int b = case_lnE(E);

    for (int k = 0; k < NB_ISO; k++) {
        for (int r = 0; r < 5; r++) Sig[k][r] = 0.0;

        double N = m->N[k];
        if (N == 0.0) continue;

        Sig[k][0] = N * sigma_interp_b(&iso[k].el,  E, b) * BARN;
        Sig[k][1] = N * sigma_interp_b(&iso[k].cap, E, b) * BARN;

        double A = masse_iso[k]/M_NEUTRON;
        if (E >= Ex_iso[k]*(A + 1.0)/A)
            Sig[k][2] = N * sigma_interp_b(&iso[k].ine, E, b) * BARN;

        Sig[k][3] = N * sigma_interp_b(&iso[k].alpha, E, b) * BARN;
        Sig[k][4] = Sig[k][0] + Sig[k][1] + Sig[k][2] + Sig[k][3];
        Sigma_t += Sig[k][4];
    }
    return Sigma_t;
}

int interaction_iso(double p, double Sigma_t, double Sigma_iso[NB_ISO][5]) {
    double somme = 0.0;
    for(int i = 0; i < NB_ISO; i++) {
        double add = Sigma_iso[i][4]/Sigma_t;
        if(somme <= p && p < (somme + add))
            return i;
        somme += add;
    }

    return -1;
}

int type_inter(double p, double Sigma_iso[5]) {
    double somme = 0.0;
    double Sigma_t = Sigma_iso[4];
    for(int i = 0; i < 4; i++) {
        double add = Sigma_iso[i]/Sigma_t;
        if(somme <= p && p < (somme + add))
            return i;
        somme += add;
    }

    return -1;
}

#define KT    0.0253   // eV, kT à 293 K
#define E_TH  0.1      // eV, environ 4kT : en dessous le neutron est thermique

//diffusion inélastique, Ex = 0 -> élastique
void diffusion_inelastique(double A, double Ex, double *E, double *u, double *v)
{
    double kappa = 1.0 - (A + 1.0)*Ex/(A*(*E));
    if (kappa < 0.0) kappa = 1.0;          //sous le seuil : choc elastique
    double Ap = A*sqrt(kappa);

    double mu_c = 2.0*unif() - 1.0;        //cosinus de deviation dans le c.d.m., uniforme
    double d2 = 1.0 + Ap*Ap + 2.0*Ap*mu_c; //(A+1)^2 E'/E
    *E *= d2/((A + 1.0)*(A + 1.0));

    if (*E < E_TH) {                       //neutron thermique : maxwellienne, direction isotrope
        *E = -KT*log(unif()*unif());
        double phi = 2.0*M_PI*unif();
        *u = cos(phi);
        *v = sin(phi);
        return;
    }

    double mu_l = (1.0 + Ap*mu_c)/sqrt(d2); //cosinus de deviation dans le labo
    double s = sqrt(fmax(0.0, 1.0 - mu_l*mu_l));
    if (unif() < 0.5) s = -s;              //2D : deviation a gauche ou a droite
    double u2 = mu_l*(*u) - s*(*v);
    double v2 = s*(*u) + mu_l*(*v);
    double nrm = sqrt(u2*u2 + v2*v2);
    *u = u2/nrm;
    *v = v2/nrm;
}

double eps(double E, long *n_th, long *n_epi, long *n_rap) {
    if(E < 0)
        return -1;
    else if(E < 0.125) {
        (*n_th)++;
        return 0.9;
    }

    else if(E >= 0.125 && E < 10) {
        (*n_epi)++;
        return 0.1;
    }
    else {
        (*n_rap)++;
        return 0.001;
    }
}