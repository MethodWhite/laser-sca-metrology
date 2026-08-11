/*
 * smi_core.c — Modelo físico de Self-Mixing Interferometry (SMI)
 *
 * Implementa:
 *   1. Ecuación de exceso de fase de Lang-Kobayashi (estado estacionario)
 *   2. Parámetro de retroalimentación C (feedback parameter)
 *   3. Contraste de franjas limitado por longitud de coherencia
 *   4. Link budget: potencia de retorno para blanco difuso y retroreflector
 *   5. SNR fotónico en régimen de conteo de fotones
 *
 * Compilar (enlazando -lm):
 *   gcc -O2 -Wall -Wextra -o build/smi_core src/c/smi_core.c -lm
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ */
/* Constantes                                                          */
/* ------------------------------------------------------------------ */
#define SPEED_OF_LIGHT 2.99792458e8   /* m/s */
#define PI 3.14159265358979323846

/* ------------------------------------------------------------------ */
/* Estructuras                                                         */
/* ------------------------------------------------------------------ */
typedef struct {
    double wavelength;   /* m, longitud de onda del láser */
    double linewidth;    /* Hz, ancho de línea (FWHM) */
    double power;        /* W, potencia óptica de salida */
    double alpha;        /* factor de mejora de línea (linewidth enhancement) */
    double r2;           /* reflectividad de la faceta de salida */
    double rext;         /* reflectividad efectiva del blanco */
    double n_in;         /* índice de refracción de la cavidad interna */
    double l_in;         /* m, longitud de la cavidad interna */
} laser_params_t;

typedef struct {
    double distance;     /* m, distancia al blanco */
    double A_target;     /* m^2, área efectiva del blanco */
    double reflectivity; /* albedo del blanco (0..1) */
    double A_receiver;   /* m^2, área del receptor */
    int   retroreflector;/* 1 = corner cube, 0 = difuso Lambertiano */
} target_params_t;

/* ------------------------------------------------------------------ */
/* Longitud de coherencia:  L_c = c / Delta_nu                        */
/* ------------------------------------------------------------------ */
double coherence_length(double linewidth_hz) {
    if (linewidth_hz <= 0.0) return INFINITY;
    return SPEED_OF_LIGHT / linewidth_hz;
}

/* ------------------------------------------------------------------ */
/* Parámetro de retroalimentación C (Lang-Kobayashi, régimen débil)   */
/*                                                                     */
/*   kappa = (1 - R2) * sqrt(R_ext / R2)     (acoplamiento)            */
/*   tau_ext = 2*L/c        tau_in = 2*n*l_in/c                       */
/*   C = kappa * (tau_ext / tau_in) * sqrt(1 + alpha^2)               */
/* ------------------------------------------------------------------ */
double feedback_parameter(const laser_params_t *l, const target_params_t *t) {
    double kappa = (1.0 - l->r2) * sqrt(t->reflectivity / l->r2);
    double tau_ext = 2.0 * t->distance / SPEED_OF_LIGHT;
    double tau_in  = 2.0 * l->n_in * l->l_in / SPEED_OF_LIGHT;
    if (tau_in <= 0.0) return 0.0;
    return kappa * (tau_ext / tau_in) * sqrt(1.0 + l->alpha * l->alpha);
}

/* ------------------------------------------------------------------ */
/* Ecuación de exceso de fase (steady state):                          */
/*   phi_F = phi_0 - C * sin(phi_F + arctan(alpha))                   */
/* Resuelta por iteración de Newton. Devuelve phi_F.                  */
/* ------------------------------------------------------------------ */
double excess_phase(double phi0, double C, double alpha) {
    double atan_a = atan(alpha);
    double phi = phi0;
    int i;
    if (C < 1.0) {
        /* Régimen débil: solución única, basta iteración directa */
        for (i = 0; i < 200; i++) {
            phi = phi0 - C * sin(phi + atan_a);
        }
        return phi;
    }
    /* Régimen moderado/fuerte: Newton con suave */
    for (i = 0; i < 100; i++) {
        double g = phi - phi0 + C * sin(phi + atan_a);
        double dg = 1.0 + C * cos(phi + atan_a);
        if (fabs(dg) < 1e-12) dg = (dg < 0 ? -1e-12 : 1e-12);
        double step = g / dg;
        phi -= step;
        if (fabs(step) < 1e-12) break;
    }
    return phi;
}

/* ------------------------------------------------------------------ */
/* Contraste de franjas limitado por coherencia:                       */
/*   V = exp(-(pi * Delta_nu * tau) / sqrt(ln 2))  ~ exp(-L/L_c)      */
/* Aproximación de coherencia de primer orden (visibilidad).          */
/* ------------------------------------------------------------------ */
double fringe_contrast(double distance, double coherence_len) {
    if (isinf(coherence_len)) return 1.0;
    if (coherence_len <= 0.0) return 0.0;
    return exp(-distance / coherence_len);
}

/* ------------------------------------------------------------------ */
/* Link budget — blanco difuso (Lambertiano):                          */
/*   P_r = P_t * rho * A_t * A_r / (pi^2 * R^4)                       */
/*   (con A_t área efectiva proyectada del blanco)                     */
/* ------------------------------------------------------------------ */
double link_budget_diffuse(const laser_params_t *l, const target_params_t *t) {
    double R2 = t->distance * t->distance;
    double R4 = R2 * R2;
    double denom = PI * PI * R4;
    if (denom <= 0.0) return 0.0;
    return l->power * t->reflectivity * t->A_target * t->A_receiver / denom;
}

/* ------------------------------------------------------------------ */
/* Link budget — retroreflector (corner cube, divergencia difracción)  */
/*   El haz retorna con divergencia ~ 2.44*lambda/D_cc.                */
/*   P_r = P_t * rho_cc * (A_r / (lambda^2 * R^2)) * (D_cc^4 / 2.44^2) */
/*   Forma simplificada de la ecuación de retorno para catadióptrico.  */
/* ------------------------------------------------------------------ */
double link_budget_retro(const laser_params_t *l, const target_params_t *t) {
    double D_cc = sqrt(t->A_target);            /* apertura del corner cube */
    double theta_r = 2.44 * l->wavelength / D_cc; /* divergencia del retorno */
    double spot_r  = theta_r * t->distance;       /* tamaño del spot en receptor */
    double spot_area = PI * spot_r * spot_r / 4.0;
    double captured = (spot_area > 0.0) ? fmin(t->A_receiver / spot_area, 1.0) : 0.0;
    return l->power * t->reflectivity * captured;
}

/* ------------------------------------------------------------------ */
/* SNR fotónico (régimen de conteo):                                   */
/*   N_signal = P_r * t_obs / (h*nu); N_noise = sqrt(N_signal + N_bg) */
/*   SNR = N_signal / sqrt(N_signal + N_bg)                            */
/* ------------------------------------------------------------------ */
double photon_snr(double P_return, double t_obs, double wavelength,
                  double P_bg, double quantum_efficiency) {
    double h = 6.62607015e-34;
    double nu = SPEED_OF_LIGHT / wavelength;
    double Ephoton = h * nu;
    double N_sig = (P_return * t_obs / Ephoton) * quantum_efficiency;
    double N_bg  = (P_bg * t_obs / Ephoton) * quantum_efficiency;
    if (N_sig <= 0.0) return 0.0;
    return N_sig / sqrt(N_sig + N_bg);
}

/* ------------------------------------------------------------------ */
/* Resolución teórica de distancia por fase:                           */
/*   delta_L = (lambda / (4*pi*C)) * delta_phi  (cerca de régimen débil)*/
/* ------------------------------------------------------------------ */
double phase_resolution(double wavelength, double C) {
    double denom = 4.0 * PI * (C > 0.5 ? C : 1.0);
    return wavelength / denom;
}

/* ------------------------------------------------------------------ */
/* Demo / CLI                                                          */
/* ------------------------------------------------------------------ */
static void print_results(const laser_params_t *l, const target_params_t *t) {
    double Lc = coherence_length(l->linewidth);
    double C = feedback_parameter(l, t);
    double V = fringe_contrast(t->distance, Lc);
    double P_diff = link_budget_diffuse(l, t);
    double P_retro = link_budget_retro(l, t);
    double SNR_diff = photon_snr(P_diff, 1.0, l->wavelength, 0.0, 0.7);
    double SNR_retro = photon_snr(P_retro, 1.0, l->wavelength, 0.0, 0.7);

    printf("=== Self-Mixing Interferometry — Modelo físico ===\n");
    printf("Laser: lambda=%.3e m, Delta_nu=%.3e Hz, P=%.3e W\n",
           l->wavelength, l->linewidth, l->power);
    printf("Longitud de coherencia Lc = %.3e m (%.3f km)\n", Lc, Lc / 1e3);
    printf("Distancia al blanco      = %.3e m\n", t->distance);
    printf("Parametro de feedback C  = %.6f\n", C);
    printf("Contraste de franjas V   = %.6f\n", V);
    printf("P_retorno (difuso)       = %.6e W\n", P_diff);
    printf("P_retorno (retroreflector)= %.6e W\n", P_retro);
    printf("SNR fotones/s (difuso)   = %.6f\n", SNR_diff);
    printf("SNR fotones/s (retro)    = %.6f\n", SNR_retro);
    printf("Resolucion por fase      = %.3e m\n", phase_resolution(l->wavelength, C));
    printf("\nRegimen de feedback: ");
    if (C < 1.0)      printf("DEBIL (franjas cosenoidales, sin histéresis)\n");
    else if (C < 4.6) printf("MODERADO (histéresis, franjas asimétricas)\n");
    else              printf("FUERTE (efecto de realimentación inyectada)\n");
}

static double parse_double(const char *s) {
    return strtod(s, NULL);
}

int main(int argc, char **argv) {
    laser_params_t laser = {
        .wavelength = 850e-9,
        .linewidth  = 1e6,       /* 1 MHz DFB */
        .power      = 5e-3,      /* 5 mW */
        .alpha      = 3.0,       /* factor típico de diodo */
        .r2         = 0.32,      /* reflectividad de faceta AR */
        .rext       = 0.05,      /* reflectividad efectiva blanco */
        .n_in       = 3.5,       /* GaAs */
        .l_in       = 300e-6,    /* cavidad de 300 µm */
    };
    target_params_t target = {
        .distance     = 1.0,
        .A_target     = 1e-4,    /* 1 cm^2 */
        .reflectivity = 0.5,
        .A_receiver   = PI * 0.025 * 0.025, /* apertura 50 mm */
        .retroreflector = 0,
    };

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--distance") && i + 1 < argc)
            target.distance = parse_double(argv[++i]);
        else if (!strcmp(argv[i], "--wavelength") && i + 1 < argc)
            laser.wavelength = parse_double(argv[++i]);
        else if (!strcmp(argv[i], "--linewidth") && i + 1 < argc)
            laser.linewidth = parse_double(argv[++i]);
        else if (!strcmp(argv[i], "--power") && i + 1 < argc)
            laser.power = parse_double(argv[++i]);
        else if (!strcmp(argv[i], "--coherence") && i + 1 < argc)
            laser.linewidth = SPEED_OF_LIGHT / parse_double(argv[++i]);
        else if (!strcmp(argv[i], "--alpha") && i + 1 < argc)
            laser.alpha = parse_double(argv[++i]);
        else if (!strcmp(argv[i], "--rext") && i + 1 < argc)
            laser.rext = parse_double(argv[++i]);
        else if (!strcmp(argv[i], "--aperture") && i + 1 < argc) {
            double d = parse_double(argv[++i]);
            target.A_receiver = PI * d * d / 4.0;
        }
        else if (!strcmp(argv[i], "--retro"))
            target.retroreflector = 1;
    }

    print_results(&laser, &target);
    return 0;
}
