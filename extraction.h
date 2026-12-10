#include <stdio.h>
#include <stdlib.h>

#define NB_ISO 14
#define DOSSIER_XS "donnees_xs"

//abondances atomiques naturelles (NIST, Berglund & Wieser 2009)
#define AB_H1   0.999885
#define AB_C12  0.9893
#define AB_B10  0.199
#define AB_B11  0.801
#define AB_FE54 0.05845
#define AB_FE56 0.91754
#define AB_FE58 0.00282

#define NB_MAT 5
#define NA   6.02214076e23   //[mol^-1]
#define BARN 1e-24           //Sigma[cm^-1] = N[cm^-3] * sigma[barn] * BARN

//masses molaires de l'element naturel [g/mol]
#define MM_H   1.008
#define MM_C   12.011
#define MM_B   10.811
#define MM_FE  55.845
#define MM_CD  112.414
#define MM_AU  196.966569

//masses volumiques [g/cm^3]
#define RHO_PE 0.94
#define RHO_B  2.32
#define RHO_FE 7.874
#define RHO_CD 8.65
#define RHO_AU 19.30
#define W_B    0.05          //fraction massique de bore dans le PE boré

static const double ab_cd[8] = {   //Cd106 ... Cd116
    0.0125, 0.0089, 0.1249, 0.1280, 0.2413, 0.1222, 0.2873, 0.0749
};

static const char *noms_iso[NB_ISO] = {
    "H1", "C12", "B10", "B11", "FeNat", "Au197",
    "Cd106", "Cd108", "Cd110", "Cd111", "Cd112", "Cd113", "Cd114", "Cd116"
};

//index en ln(E) pour accélérer la recherche dans les tables
#define NH      8192
#define LNE_MIN (-11.512925464970229)   //ln(1e-5 eV)
#define LNE_MAX ( 16.811242831518264)   //ln(2e7 eV)
#define DLN     ((LNE_MAX - LNE_MIN) / NH)

typedef struct {
    int n;
    double *E;     //[eV]
    double *sigma; //[barn]
    int *h;        //h[b] = dernier i tel que E[i] <= exp(LNE_MIN + b*DLN), b = 0..NH
} Table;

typedef struct {
    char nom[8];
    Table el, cap, ine, alpha; //MT 2, 102, 4, 107 (n = 0 si pas de fichier)
    double dens;               //[cm^-3]
    double fract;               
} Isotope;

enum { I_H1, I_C12, I_B10, I_B11, I_FE56, I_AU197,
       I_CD106, I_CD108, I_CD110, I_CD111, I_CD112, I_CD113, I_CD114, I_CD116 };

enum { MAT_PE_BORE, MAT_PE, MAT_FE, MAT_CD, MAT_AU };

typedef struct {
    const char *nom;
    double rho;            //[g/cm^3]
    double N[NB_ISO];      //[cm^-3], 0 si l'isotope n'est pas dans le materiau
} Materiau;

//premier niveau excité [eV], 0 = pas d'inélastique
//seuls les niveaux de seuil < 2 MeV sont gardés : le premier de Fe56 (seuil 0.86 MeV), pas C12 (4.81 MeV)
const double Ex_iso[NB_ISO] = {
    [I_FE56] = 0.8468e6,
};

//masses atomiques relatives [u], meme ordre que l'enum (NIST, AME2012)
static const double masse_iso[NB_ISO] = {
    1.00782503223, 12.0, 10.01293695, 11.00930536, 55.845, 196.96656879,
    105.9064599, 107.9041834, 109.90300661, 110.90418287, 111.90276287,
    112.90440813, 113.90336509, 115.90476315
};

static void init_materiaux(Materiau *mat)
{
    for (int m = 0; m < NB_MAT; m++)
        for (int i = 0; i < NB_ISO; i++) mat[m].N[i] = 0.0;

    double MM_PE = 2 * MM_C + 4 * MM_H;   //motif C2H4

    //polyethylene pur (spheres)
    double Nm = RHO_PE * NA / MM_PE;
    mat[MAT_PE].nom = "PE";
    mat[MAT_PE].rho = RHO_PE;
    mat[MAT_PE].N[I_H1]  = 4 * Nm * AB_H1;
    mat[MAT_PE].N[I_C12] = 2 * Nm * AB_C12;

    //polyethylene borre (blocs, porte), W_B en masse, volumes additifs
    double rho_pb = 1.0 / ((1.0 - W_B) / RHO_PE + W_B / RHO_B);
    double N_pe = (1.0 - W_B) * rho_pb * NA / MM_PE;
    double N_b  = W_B * rho_pb * NA / MM_B;
    mat[MAT_PE_BORE].nom = "PE_bore";
    mat[MAT_PE_BORE].rho = rho_pb;
    mat[MAT_PE_BORE].N[I_H1]  = 4 * N_pe * AB_H1;
    mat[MAT_PE_BORE].N[I_C12] = 2 * N_pe * AB_C12;
    mat[MAT_PE_BORE].N[I_B10] = N_b * AB_B10;
    mat[MAT_PE_BORE].N[I_B11] = N_b * AB_B11;

    //fer naturel : tables FeNat (Fe54, Fe56, Fe57, Fe58 ponderes par les abondances,
    //construites par construit_fenat.py) ; inelastique : premier niveau de Fe56
    mat[MAT_FE].nom = "Fe";
    mat[MAT_FE].rho = RHO_FE;
    mat[MAT_FE].N[I_FE56] = RHO_FE * NA / MM_FE;

    //cadmium naturel
    double N_cd = RHO_CD * NA / MM_CD;
    mat[MAT_CD].nom = "Cd";
    mat[MAT_CD].rho = RHO_CD;
    for (int k = 0; k < 8; k++)
        mat[MAT_CD].N[I_CD106 + k] = N_cd * ab_cd[k];

    //or
    mat[MAT_AU].nom = "Au";
    mat[MAT_AU].rho = RHO_AU;
    mat[MAT_AU].N[I_AU197] = RHO_AU * NA / MM_AU;
}

//somme N_k A_k / NA doit redonner rho, au deficit ppres des isotopes non modelises
static void verif_materiaux(const Materiau *mat)
{
    for (int m = 0; m < NB_MAT; m++) {
        double s = 0.0;
        for (int i = 0; i < NB_ISO; i++) s += mat[m].N[i] * masse_iso[i] / NA;
        printf("%-8s rho=%.4f  somme=%.4f  ecart=%+.2f %%\n",
               mat[m].nom, mat[m].rho, s, 100.0 * (s / mat[m].rho - 1.0));
        for (int i = 0; i < NB_ISO; i++)
            if (mat[m].N[i] > 0.0)
                printf("    %-6s N = %.4e cm^-3\n", noms_iso[i], mat[m].N[i]);
    }
}

//construit l'index : pour chaque case en ln(E), où commencer la recherche
static void construit_index(Table *T)
{
    T->h = malloc((NH + 1) * sizeof(int));
    int i = 0;
    for (int b = 0; b <= NH; b++) {
        double Eb = exp(LNE_MIN + b * DLN);
        while (i + 1 < T->n && T->E[i + 1] <= Eb) i++;
        T->h[b] = i;
    }
    T->h[0] = 0;          //bornes forcées : couvre aussi E < 1e-5 eV et E > 2e7 eV
    T->h[NH] = T->n - 1;
}

static int lit_table(const char *chemin, Table *T) {
    T->n = 0;
    T->E = NULL;
    T->sigma = NULL;
    T->h = NULL;

    FILE *f = fopen(chemin, "r");
    if (f == NULL) return 0;

    int taille = 1024;
    T->E = malloc(taille * sizeof(double));
    T->sigma = malloc(taille * sizeof(double));

    char ligne[256];
    while (fgets(ligne, sizeof ligne, f)) {
        double e, s;
        if (sscanf(ligne, "%lf %lf", &e, &s) != 2) continue;
        if (T->n == taille) {
            taille *= 2;
            T->E = realloc(T->E, taille * sizeof(double));
            T->sigma = realloc(T->sigma, taille * sizeof(double));
        }
        T->E[T->n] = e;
        T->sigma[T->n] = s;
        T->n++;
    }
    fclose(f);
    if (T->n > 0) construit_index(T);
    return T->n;
}

static int charge_isotope(Isotope *iso, const char *nom) {
    int mt[4] = {2, 102, 4, 107};
    Table *tab[4] = {&iso->el, &iso->cap, &iso->ine, &iso->alpha};
    char chemin[128];
    int lus = 0;

    snprintf(iso->nom, sizeof iso->nom, "%s", nom);
    iso->dens = 0.0;
    for (int k = 0; k < 4; k++) {
        snprintf(chemin, sizeof chemin, "%s/%s_MT%d.dat", DOSSIER_XS, nom, mt[k]);
        if (lit_table(chemin, tab[k]) > 0) lus++;
    }
    return lus;
}

static int charge_tout(Isotope *iso) {
    int erreurs = 0;
    for (int i = 0; i < NB_ISO; i++) {
        charge_isotope(&iso[i], noms_iso[i]);
        if (iso[i].el.n == 0 || iso[i].cap.n == 0) 
            erreurs++;
    }
    return erreurs;
}

static void libere_tout(Isotope *iso) {
    for (int i = 0; i < NB_ISO; i++) {
        Table *tab[4] = {&iso[i].el, &iso[i].cap, &iso[i].ine, &iso[i].alpha};
        for (int k = 0; k < 4; k++) {
            free(tab[k]->E);
            free(tab[k]->sigma);
            free(tab[k]->h);
            tab[k]->n = 0;
        }
    }
}
//reactions d'activation du fer, utilisees seulement pour le comptage (tache c)
#define NB_ACT 4
enum { A_FE54_NG, A_FE58_NG, A_FE54_NP, A_FE56_NP };

static const char *noms_act[NB_ACT] = {
    "Fe54_MT102",   //Fe54(n,g) -> Fe55, 2.7 ans
    "Fe58_MT102",   //Fe58(n,g) -> Fe59, 44.5 j
    "Fe54_MT103",   //Fe54(n,p) -> Mn54, 312 j
    "Fe56_MT103"    //Fe56(n,p) -> Mn56, 2.6 h
};
static const char *produit_act[NB_ACT] = { "Fe55", "Fe59", "Mn54", "Mn56" };
static const double ab_act[NB_ACT] = { AB_FE54, AB_FE58, AB_FE54, AB_FE56 };

Table act[NB_ACT];
double N_act[NB_ACT];   //[cm^-3]

static int charge_activation(void)
{
    char chemin[128];
    int erreurs = 0;
    double N_fe = RHO_FE * NA / MM_FE;
    for (int k = 0; k < NB_ACT; k++) {
        snprintf(chemin, sizeof chemin, "%s/%s.dat", DOSSIER_XS, noms_act[k]);
        if (lit_table(chemin, &act[k]) == 0) {
            fprintf(stderr, "fichier manquant : %s\n", chemin);
            erreurs++;
        }
        N_act[k] = N_fe * ab_act[k];
    }
    return erreurs;
}

static void libere_activation(void)
{
    for (int k = 0; k < NB_ACT; k++) {
        free(act[k].E);
        free(act[k].sigma);
        free(act[k].h);
        act[k].n = 0;
    }
}
