/**
 * @file    flight_sim.c
 * @brief   Uçuş algoritması senaryo testleri (PC).
 *
 * Kullanım:
 *   ./flight_sim                 tüm senaryolar (başarısızlıkta çıkış kodu 1)
 *   ./flight_sim -v <isim>       tek senaryo, olayları ayrıntılı yazar
 *   ./flight_sim csv <isim>      tek senaryo, 20 Hz CSV (grafik için)
 *   ./flight_sim sutcsv <isim>   SUT senaryosunun 10 Hz test cihazı profili
 *                                (tools/test_device_sim.py girdisi)
 *   ./flight_sim mc <N>          N koşuluk Monte Carlo (rastgele motor/rüzgâr/sensör)
 *
 * Her senaryo, firmware/core/flight/flight_algo.c'yi (kartta koşan kodun
 * BİREBİR aynısı) sim_model.c'nin ürettiği sensör verisiyle besler ve
 * olay zamanlarını gerçek fizikle karşılaştırır.
 */
#include "flight_algo.h"
#include "sim_model.h"
#include "testif_bridge.h"
#include "testif_proto.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PHYS_DT     0.001    /* fizik 1 kHz              */
#define FLIGHT_DIV  5        /* algoritma 200 Hz          */
#define BARO_DIV    4        /* baro 50 Hz                */
#define SUT_DIV     100      /* SUT verisi 10 Hz          */

typedef enum { MODE_SENSORS = 0, MODE_SUT = 1 } run_mode_t;

typedef struct {
    const char *name;
    const char *desc;
    void (*setup)(sim_params_t *p);
    run_mode_t mode;
    int   sut_variant;        /* 0: özgül kuvvet, 1: kinematik ivme, 2: açı yok */
    bool  expect_launch, expect_drogue, expect_main, expect_landed;
    float max_drogue_delay_s; /* gerçek apogeden sonra izin verilen gecikme */
    float max_launch_delay_s; /* 0 = varsayılan 0.6 s                       */
} scenario_t;

typedef struct {
    bool   launched, drogue, main, landed;
    double t_launch, t_drogue, t_main, t_landed;
    double h_true_at_main, h_true_at_drogue, v_true_at_drogue, h_true_at_land;
    double t_calib;
    double t_k3_early, t_tilt_early; /* K3 / SUT Bit 3 tırmanışta erken (0 = yok) */
    float  h_max_est;
    int    n_drogue, n_main;
    double apogee_t, apogee_h, ignition_t;
    double max_h_err;         /* uçuş boyunca |h_est - h_true| maks (baro kilidi dışı) */
    bool   pass;
    char   why[160];
} result_t;

/* ======================================================================= */
/* SENARYOLAR                                                              */
/* ======================================================================= */
static void sc_nominal(sim_params_t *p) { (void)p; }
static void sc_wind(sim_params_t *p) { p->wind_ms = 10.0f; p->elev_deg = 80.0f; p->roll_dps = 200.0f; }
/* 4 tur/s dönüş, IMU eksenden 3 cm uzakta: ~1.9 g merkezcil ivme */
static void sc_roll(sim_params_t *p) { p->roll_dps = 1440.0f; p->imu_r_m = 0.03f; }
static void sc_sat(sim_params_t *p) { p->thrust_n = 4200.0f; p->burn_s = 1.9f; }
static void sc_super(sim_params_t *p) { p->thrust_n = 3100.0f; p->burn_s = 3.6f; p->m_wet = 23.0f; }
static void sc_b0dead(sim_params_t *p) { p->baro_dead_t[0] = -1000.0f; }
static void sc_b1stuck(sim_params_t *p) { p->baro_stuck_t[1] = 8.0f; }
static void sc_b0jump(sim_params_t *p) { p->baro_jump_t[0] = 12.0f; p->baro_jump_m[0] = 200.0f; }
static void sc_bothdead(sim_params_t *p) { p->baro_dead_t[0] = 5.0f; p->baro_dead_t[1] = 5.0f; }
/* İki baro t=5-55 s arası kesik (ör. I2C hattı takıldı), sonra geri
 * geliyor: kart baro'suz drogue altında havada "indi" dememeli, baro
 * dönünce ana paraşütü 400-600 m'de açmalı. */
static void sc_baroglitch(sim_params_t *p)
{
    for (int i = 0; i < 2; i++) {
        p->baro_dead_t[i] = 5.0f;
        p->baro_revive_t[i] = 55.0f;
    }
}
static void sc_imudead(sim_params_t *p) { p->imu_dead_t = 6.0f; }
static void sc_imudead_boot(sim_params_t *p) { p->imu_dead_t = -1000.0f; }
static void sc_reset_asc(sim_params_t *p) { p->reset_t = 10.0f; }
static void sc_reset_desc(sim_params_t *p) { p->reset_t = 40.0f; }
static void sc_knock(sim_params_t *p) { p->knock_t = -3.0f; p->knock_g = 6.0f; p->knock_ms = 40.0f; }
/* Açılış kalibrasyonunun (t = -8 .. -6 s) ilk 15 ms'sinde anahtar darbesi */
static void sc_calknock(sim_params_t *p) { p->knock_t = -7.995f; p->knock_g = 6.0f; p->knock_ms = 40.0f; }
static void sc_longpad(sim_params_t *p) { p->pad_wait_s = 600.0f; p->weather_drift_pa_s = -0.08f; }
static void sc_noign(sim_params_t *p) { p->thrust_n = 0.0f; }
static void sc_lowapo(sim_params_t *p) { p->thrust_n = 900.0f; p->burn_s = 2.0f; }

static const scenario_t scenarios[] = {
    /* isim, açıklama, kurulum, mod, SUT varyantı,
     * beklenen: kalkış, drogue, ana, iniş, maks drogue gecikmesi [s], maks kalkış gecikmesi [s] */
    { "nominal",      "M sınıfı, 4 m/s rüzgâr, 85° rampa",              sc_nominal,      MODE_SENSORS, 0, true,  true,  true,  true,  2.0f, 0.0f },
    { "wind10",       "10 m/s rüzgâr, 80° rampa, 200 °/s dönüş",        sc_wind,         MODE_SENSORS, 0, true,  true,  true,  true,  2.0f, 0.0f },
    { "roll_4hz",     "4 tur/s dönüş, IMU eksenden 3 cm (merkezcil ivme)", sc_roll,        MODE_SENSORS, 0, true,  true,  true,  true,  2.0f, 0.0f },
    { "acc_sat",      "yüksek itki, ivmeölçer 16 g'de doyar",           sc_sat,          MODE_SENSORS, 0, true,  true,  true,  true,  2.0f, 0.0f },
    { "supersonic",   "Mach > 1, transonik baro hatası",                sc_super,        MODE_SENSORS, 0, true,  true,  true,  true,  2.0f, 0.0f },
    { "baro0_dead",   "BMP280 açılıştan beri yok",                      sc_b0dead,       MODE_SENSORS, 0, true,  true,  true,  true,  2.0f, 0.0f },
    { "baro1_stuck",  "BME280 t=8 s'de donuyor",                        sc_b1stuck,      MODE_SENSORS, 0, true,  true,  true,  true,  2.0f, 0.0f },
    { "baro0_jump",   "BMP280 t=12 s'de +200 m sıçrıyor",               sc_b0jump,       MODE_SENSORS, 0, true,  true,  true,  true,  2.0f, 0.0f },
    { "baros_dead",   "iki baro t=5 s'de ölüyor (yalnız IMU apoge)",    sc_bothdead,     MODE_SENSORS, 0, true,  true,  false, false, 2.0f, 0.0f },
    { "baros_glitch", "iki baro 5-55 s kesik (havada iniş YOK, ana açılır)", sc_baroglitch, MODE_SENSORS, 0, true,  true,  true,  true,  2.0f, 0.0f },
    { "imu_dead",     "IMU t=6 s'de ölüyor (yalnız baro emniyeti)",     sc_imudead,      MODE_SENSORS, 0, true,  true,  true,  true,  4.0f, 0.0f },
    { "imu_dead_boot","IMU hiç yok (baro ile kalkış + emniyet)",        sc_imudead_boot, MODE_SENSORS, 0, true,  true,  true,  true,  4.0f, 3.0f },
    { "reset_ascent", "t=10 s'de watchdog reset",                       sc_reset_asc,    MODE_SENSORS, 0, true,  true,  true,  true,  2.0f, 0.0f },
    { "reset_descent","t=40 s'de watchdog reset (drogue altında)",      sc_reset_desc,   MODE_SENSORS, 0, true,  true,  true,  true,  2.0f, 0.0f },
    { "pad_knock",    "rampada 6 g / 40 ms darbe (yanlış kalkış yok)",  sc_knock,        MODE_SENSORS, 0, true,  true,  true,  true,  2.0f, 0.0f },
    { "cal_knock",    "kalibrasyonun başında 6 g darbe (baştan alınır)", sc_calknock,    MODE_SENSORS, 0, true,  true,  true,  true,  2.0f, 0.0f },
    { "pad_10min",    "rampada 10 dk bekleme + hava basıncı kayması",   sc_longpad,      MODE_SENSORS, 0, true,  true,  true,  true,  2.0f, 0.0f },
    { "no_ignition",  "motor ateşlenmiyor (hiçbir şey olmamalı)",       sc_noign,        MODE_SENSORS, 0, false, false, false, false, 0.0f, 0.0f },
    { "low_apogee",   "zayıf motor, apoge < 500 m (kilit: ayrılma yok)", sc_lowapo,      MODE_SENSORS, 0, true,  false, false, true,  0.0f, 2.5f },
    { "sut_specific", "SUT 10 Hz, ivme = özgül kuvvet (g dahil)",       sc_nominal,      MODE_SUT,     0, true,  true,  true,  true,  2.0f, 0.0f },
    { "sut_kinematic","SUT 10 Hz, ivme = kinematik (g hariç)",          sc_nominal,      MODE_SUT,     1, true,  true,  true,  true,  2.0f, 0.0f },
    { "sut_no_angle", "SUT 10 Hz, açılar hep 0 (KRİTER-3 ile)",         sc_nominal,      MODE_SUT,     2, true,  true,  true,  true,  2.0f, 0.0f },
};
#define N_SCEN (sizeof(scenarios) / sizeof(scenarios[0]))

/* ======================================================================= */
static uint32_t to_ms(const sim_state_t *s, const sim_params_t *p)
{
    return (uint32_t)llround((s->t + (double)p->pad_wait_s + 0.5) * 1000.0);
}

static void print_events(const falgo_t *a, const sim_state_t *s)
{
    static const char *const names[] = { "CALIB_DONE", "LAUNCH", "BURNOUT", "APOGEE", "MAIN",
                                         "LANDED", "BARO0_EXCL", "BARO1_EXCL", "LOCKOUT_DONE" };
    for (unsigned i = 0; i < 9; i++) {
        if (a->events & (1u << i)) {
            printf("    t=%8.3f  %-12s durum=%-6s h_est=%8.1f v_est=%7.1f | h_gerçek=%8.1f v_gerçek=%7.1f tilt=%5.1f\n",
                   s->t, names[i], falgo_state_name(a->state), (double)a->h, (double)a->v,
                   s->h, s->vh, (double)a->tilt_deg);
        }
    }
}

/** SUT test cihazı: gerçek fizikten 36 baytlık paket üretir. */
static void sut_frame(const sim_state_t *s, const sim_params_t *p, int variant, uint8_t out[TIF_DATA_LEN])
{
    float qa[4];
    sim_true_quat(s, qa);
    quat_t q = { qa[0], qa[1], qa[2], qa[3] };
    tif_data_t d;
    double hm = p->pad_msl_m + s->h;
    d.alt_m = (float)hm + 0.3f * sim_gauss();
    d.pressure_mbar = (float)(101325.0 * pow(1.0 - 2.25577e-5 * hm, 5.25588) / 100.0) + 0.02f * sim_gauss();
    vec3_t a_ned = v3((float)s->ax, 0.0f, (float)(-s->ah));
    /* variant 2: cihaz tutum simüle etmiyor -> açılar 0 ve ivme de dik
     * duruşa göre (kendi içinde tutarlı veri). */
    quat_t qa_ = (variant == 2) ? att_vertical_quat() : q;
    vec3_t acc = (variant == 1) ? q_rotate_inv(qa_, a_ned)
                                : q_rotate_inv(qa_, v3_sub(a_ned, v3(0.0f, 0.0f, FC_G0)));
    d.acc[0] = acc.x;
    d.acc[1] = acc.y;
    d.acc[2] = acc.z;
    quat_t qrel = q_mul(q_conj(att_vertical_quat()), q);
    vec3_t e = q_to_euler_zyx(qrel);
    d.ang[0] = (variant == 2) ? 0.0f : e.x * FC_RAD2DEG;
    d.ang[1] = (variant == 2) ? 0.0f : e.y * FC_RAD2DEG;
    d.ang[2] = (variant == 2) ? 0.0f : e.z * FC_RAD2DEG;
    (void)tif_build_data(out, &d, 0);
}

/** sutcsv modunda SUT paketlerinin içeriği + beklenen durum bitleri yazılır. */
static FILE *g_sutcsv;

static void run(const scenario_t *sc, const sim_params_t *pp, result_t *r, int verbose, FILE *csv)
{
    sim_params_t p = *pp;
    sim_state_t s;
    sim_init(&s, &p);
    memset(r, 0, sizeof(*r));

    falgo_cfg_t cfg;
    if (sc->mode == MODE_SUT) {
        tifb_sut_cfg(&cfg);
    } else {
        falgo_default_cfg(&cfg);
    }
    static falgo_t a;
    falgo_init(&a, &cfg);

    tif_parser_t parser;
    tif_parser_init(&parser, 0, true, 100);

    long step = 0;
    long flight_n = 0;
    double last_step_t = s.t;
    bool reset_done = false;
    double resume_t = -1e9;
    falgo_persist_t saved;
    const double t_end_max = 400.0;

    while (s.t < t_end_max) {
        sim_step(&s, &p, PHYS_DT);
        step++;

        /* --- watchdog reset simülasyonu --- */
        if (!reset_done && p.reset_t > -1e8f && s.t >= p.reset_t) {
            falgo_export(&a, &saved);
            reset_done = true;
            resume_t = s.t + 0.25;          /* açılış süresi */
            if (verbose) {
                printf("    t=%8.3f  *** MCU RESET (durum=%s kaydedildi)\n", s.t, falgo_state_name(a.state));
            }
        }
        if (reset_done && resume_t > 0.0) {
            if (s.t < resume_t) {
                continue;
            }
            falgo_init(&a, &cfg);
            falgo_import(&a, &saved, to_ms(&s, &p));
            last_step_t = s.t;
            resume_t = -1.0;
            if (verbose) {
                printf("    t=%8.3f  *** geri yüklendi (durum=%s)\n", s.t, falgo_state_name(a.state));
            }
        }

        bool do_step = false;
        falgo_input_t in;

        if (sc->mode == MODE_SENSORS) {
            if (step % FLIGHT_DIV != 0) {
                continue;
            }
            bool want_baro = (flight_n % BARO_DIV) == 0;
            flight_n++;
            sim_sensors_t ss;
            sim_sense(&s, &p, &ss, want_baro);
            memset(&in, 0, sizeof(in));
            in.t_ms = to_ms(&s, &p);
            in.dt = (float)(s.t - last_step_t);
            in.imu_valid = ss.imu_valid;
            in.imu_saturated = ss.imu_sat;
            in.gyro_saturated = ss.gyro_sat;
            in.acc = v3(ss.acc[0], ss.acc[1], ss.acc[2]);
            in.gyro = v3(ss.gyro[0], ss.gyro[1], ss.gyro[2]);
            for (int i = 0; i < 2; i++) {
                in.baro[i].valid = want_baro && ss.baro_valid[i];
                in.baro[i].p_pa = ss.baro_p[i];
                in.baro[i].alt_msl = in.baro[i].valid ? baro_altitude_m(ss.baro_p[i], FC_P0_STD_PA) : 0.0f;
            }
            do_step = true;
        } else {
            if (step % SUT_DIV != 0) {
                continue;
            }
            uint8_t fr[TIF_DATA_LEN];
            sut_frame(&s, &p, sc->sut_variant, fr);
            uint32_t now = to_ms(&s, &p);
            for (unsigned i = 0; i < TIF_DATA_LEN; i++) {
                if (tif_parser_feed(&parser, fr[i], now) == TIF_DATA) {
                    tifb_sut_to_input(&parser.data, now, (float)(s.t - last_step_t), &in);
                    do_step = true;
                }
            }
        }
        if (!do_step) {
            continue;
        }
        last_step_t = s.t;
        falgo_step(&a, &in);

        if (g_sutcsv && sc->mode == MODE_SUT) {
            const tif_data_t *d = &parser.data;
            fprintf(g_sutcsv, "%.1f,%.2f,%.2f,%.3f,%.3f,%.3f,%.2f,%.2f,%.2f,%u\n", s.t,
                    (double)d->alt_m, (double)d->pressure_mbar, (double)d->acc[0],
                    (double)d->acc[1], (double)d->acc[2], (double)d->ang[0], (double)d->ang[1],
                    (double)d->ang[2], (unsigned)a.status);
        }
        if (verbose && a.events) {
            print_events(&a, &s);
        }
        if (a.events & EV_CALIB_DONE) {
            r->t_calib = s.t;
        }
        if ((a.events & EV_LAUNCH) && !r->launched) {
            r->launched = true;
            r->t_launch = s.t;
        }
        if (a.fire_drogue) {
            r->n_drogue++;
            if (!r->drogue) {
                r->drogue = true;
                r->t_drogue = s.t;
                r->h_true_at_drogue = s.h;
                r->v_true_at_drogue = s.vh;
                s.drogue_cmd = true;
                s.drogue_cmd_t = s.t;
            }
        }
        if (a.fire_main) {
            r->n_main++;
            if (!r->main) {
                r->main = true;
                r->t_main = s.t;
                r->h_true_at_main = s.h;
                s.main_cmd = true;
                s.main_cmd_t = s.t;
            }
        }
        if ((a.events & EV_LANDED) && !r->landed) {
            r->landed = true;
            r->t_landed = s.t;
            r->h_true_at_land = s.h;
        }
        /* Tırmanışta yanlış kriterler:
         *  - K3 (v_imu <= 0) roket hâlâ > 20 m/s yükselirken doğru olmamalı
         *  - Eğim biti (K2) gerçek eğim eşiğin 10° altındayken kalkmamalı
         *    (alçak rampa açısında roket apogeden önce GERÇEKTEN yatar, o
         *    durumda bit doğrudur). */
        if ((a.state == FS_BOOST || a.state == FS_COAST) && sc->mode == MODE_SENSORS) {
            if (s.vh > 20.0 && a.imu_ok && !a.v_imu_bad && a.v_imu <= cfg.imu_apogee_vel_ms &&
                r->t_k3_early == 0.0) {
                r->t_k3_early = s.t;
            }
            if ((a.status & SB_TILT) && sim_true_tilt_deg(&s) < cfg.tilt_apogee_deg - 10.0f &&
                r->t_tilt_early == 0.0) {
                r->t_tilt_early = s.t;
            }
        }
        if (falgo_launched(&a) && !(a.health & HF_BARO_LOCKOUT) && a.baro_ok && s.phase < 5) {
            double e = fabs((double)a.h - s.h);
            if (e > r->max_h_err) {
                r->max_h_err = e;
            }
        }
        if (csv && (step % 50) == 0) {
            fprintf(csv, "%.3f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%d,%u,%u,%.2f\n", s.t, s.h, s.vh,
                    (double)a.h, (double)a.v, (double)a.baro_h, (double)sim_true_tilt_deg(&s),
                    (double)a.tilt_deg, (int)a.state, (unsigned)a.status, (unsigned)a.health,
                    (double)a.v_imu);
        }

        /* Bitiş: indikten 10 s sonra veya ateşleme yoksa 60 s */
        if (s.phase == 5 && s.t > s.landed_t + 10.0) {
            break;
        }
        if (s.phase == 0 && s.t > 60.0) {
            break;
        }
    }
    r->h_max_est = a.h_max;
    r->apogee_t = s.apogee_t;
    r->apogee_h = s.apogee_h;
    r->ignition_t = s.ignition_t;

    /* ---------------- değerlendirme ---------------- */
    r->pass = true;
    char *w = r->why;
    size_t wl = sizeof(r->why);
#define FAIL(...) do { r->pass = false; int n_ = snprintf(w, wl, __VA_ARGS__); \
                       if (n_ > 0 && (size_t)n_ < wl) { w += n_; wl -= (size_t)n_; } } while (0)
    if (sc->expect_launch) {
        if (!r->launched) {
            FAIL("kalkış algılanmadı; ");
        } else if (fabs(r->t_launch - r->ignition_t) >
                   (sc->max_launch_delay_s > 0.0f ? sc->max_launch_delay_s : 0.6f)) {
            FAIL("kalkış %.2f s geç; ", r->t_launch - r->ignition_t);
        }
    } else if (r->launched) {
        FAIL("YANLIŞ KALKIŞ; ");
    }
    if (sc->expect_drogue) {
        if (!r->drogue) {
            FAIL("drogue emri yok; ");
        } else {
            double d = r->t_drogue - r->apogee_t;
            if (d < -0.3 || d > sc->max_drogue_delay_s) {
                FAIL("drogue apoge%+.2f s; ", d);
            }
        }
    } else if (r->drogue) {
        FAIL("beklenmeyen drogue; ");
    }
    if (sc->expect_main) {
        if (!r->main) {
            FAIL("ana emri yok; ");
        } else if (r->h_true_at_main < 400.0 || r->h_true_at_main > 600.0) {
            FAIL("ana %.0f m'de (400-600 dışı); ", r->h_true_at_main);
        }
    } else if (r->main) {
        FAIL("beklenmeyen ana; ");
    }
    /* Kalibrasyon gerçek sensörlerle EN AZ cal_time_ms sürmeli; rampada
     * darbe varsa süre darbeden sonra yeniden başlamalı. */
    if (sc->mode == MODE_SENSORS) {
        double cal_start = -(double)p.pad_wait_s;
        double knock_end = (double)p.knock_t + (double)p.knock_ms * 0.001;
        if (p.knock_t > -1e8f && knock_end > cal_start && p.knock_t < cal_start + cfg.cal_time_ms * 0.001) {
            cal_start = knock_end;
        }
        if (r->t_calib - cal_start < cfg.cal_time_ms * 0.001 - 0.01) {
            FAIL("kalibrasyon %.2f s'de bitti (eksik); ", r->t_calib - cal_start);
        }
    }
    if (r->t_k3_early != 0.0) {
        FAIL("K3 tırmanışta doğru (t=%.1f s); ", r->t_k3_early);
    }
    if (r->t_tilt_early != 0.0) {
        FAIL("eğim biti gerçek eğim düşükken (t=%.1f s); ", r->t_tilt_early);
    }
    if (r->n_drogue > 1 || r->n_main > 1) {
        FAIL("çift ateşleme; ");
    }
    if (sc->expect_landed && !r->landed) {
        FAIL("iniş algılanmadı; ");
    } else if (!sc->expect_landed && r->landed) {
        FAIL("beklenmeyen iniş; ");
    }
    /* "İndi" kararı roket gerçekten yerdeyken verilmeli (LANDED geri
     * dönüşsüzdür: havada verilirse ana paraşüt hiç açılmaz). */
    if (r->landed && r->h_true_at_land > 30.0) {
        FAIL("HAVADA iniş kararı (%.0f m); ", r->h_true_at_land);
    }
#undef FAIL
}

static void print_result(const scenario_t *sc, const result_t *r)
{
    printf("%-14s apoge %6.0f m @%6.2f s | kalkış ", sc->name, r->apogee_h, r->apogee_t);
    if (r->launched) {
        printf("%+5.2f s", r->t_launch - r->ignition_t);
    } else {
        printf("  yok  ");
    }
    printf(" | drogue ");
    if (r->drogue) {
        printf("%+5.2f s (h_max_est %6.0f)", r->t_drogue - r->apogee_t, (double)r->h_max_est);
    } else {
        printf("  yok                    ");
    }
    printf(" | ana ");
    if (r->main) {
        printf("%4.0f m", r->h_true_at_main);
    } else {
        printf(" yok  ");
    }
    printf(" | iniş %s | maksHata %5.1f m | %s %s\n", r->landed ? "evet" : "yok ", r->max_h_err,
           r->pass ? "GEÇTİ" : "KALDI", r->pass ? "" : r->why);
}

static const scenario_t *find(const char *name)
{
    for (size_t i = 0; i < N_SCEN; i++) {
        if (strcmp(scenarios[i].name, name) == 0) {
            return &scenarios[i];
        }
    }
    return NULL;
}
/*============================================================================

Monte Carlo Fonksiyonu Ne işe Yarıyor ?

Sayaçları hazırlıyor: başarısız koşu sayısı, drogue gecikmesi (min, maks, toplam), ana paraşüt irtifası ve apoge irtifası için min/maks.

Senaryoyu seçiyor: orijinal hâlinde find("nominal"), yani hep nominal senaryo (bizim değişiklikle artık isimle seçilebiliyor).


/* ======================================================================= */
static int monte_carlo(int n)
{
    int fails = 0;
    double dmin = 1e9, dmax = -1e9, dsum = 0.0;
    double mmin = 1e9, mmax = -1e9;
    double amin = 1e9, amax = -1e9;
    const scenario_t *sc = find("nominal");
    for (int k = 0; k < n; k++) {
        sim_params_t p;
        sim_default_params(&p);
        sim_seed(1000u + (uint32_t)k * 7919u);
        p.seed = 77u + (uint32_t)k * 104729u;
        p.thrust_n *= sim_uniform(0.85f, 1.15f);
        p.burn_s *= sim_uniform(0.95f, 1.05f);
        p.cd0 *= sim_uniform(0.85f, 1.2f);
        p.m_wet *= sim_uniform(0.97f, 1.03f);s
        p.m_dry = p.m_wet - 3.5f;
        p.wind_ms = sim_uniform(0.0f, 9.0f);
        p.elev_deg = sim_uniform(80.0f, 88.0f);
        p.roll_dps = sim_uniform(0.0f, 250.0f);
        p.baro_offset_pa[0] = sim_uniform(-100.0f, 100.0f);
        p.baro_offset_pa[1] = sim_uniform(-100.0f, 100.0f);
        p.static_err_k = sim_uniform(0.0f, 0.015f);
        p.transonic_dp_pa = sim_uniform(0.0f, 1500.0f);
        p.acc_vib = sim_uniform(1.0f, 8.0f);
        p.pad_wait_s = sim_uniform(4.0f, 15.0f);

        result_t r;
        run(sc, &p, &r, 0, NULL);//run(...) ile uçuşu koşturuyor. Sonuç result_t içinde: kalkış, drogue ve ana zamanları, gerçek irtifalar, GEÇTİ/KALDI.

        if (!r.pass) {
            fails++;
            printf("MC #%d KALDI: %s (itki %.0f N, rüzgâr %.1f, rampa %.1f°, apoge %.0f m)\n", k, r.why,
                   (double)p.thrust_n, (double)p.wind_ms, (double)p.elev_deg, r.apogee_h);
        }
        if (r.drogue) {
            double d = r.t_drogue - r.apogee_t;
            dmin = fmin(dmin, d);
            dmax = fmax(dmax, d);
            dsum += d;
        }
        if (r.main) {
            mmin = fmin(mmin, r.h_true_at_main);
            mmax = fmax(mmax, r.h_true_at_main);
        }
        amin = fmin(amin, r.apogee_h);
        amax = fmax(amax, r.apogee_h);
    }
    printf("\nMonte Carlo: %d koşu, %d başarısız\n", n, fails); //Sonunda özet yazıyor: koşu ve başarısız sayısı, apoge aralığı, drogue gecikmesinin min/ort/maks değeri, ana paraşütün açıldığı gerçek irtifa aralığı. Başarısız varsa çıkış kodu 1
    printf("  apoge aralığı            : %.0f .. %.0f m\n", amin, amax);
    printf("  drogue gecikmesi (apoge+): min %.2f  ort %.2f  maks %.2f s\n", dmin, dsum / n, dmax);
    printf("  ana paraşüt gerçek irtifa: %.0f .. %.0f m\n", mmin, mmax);

    return fails ? 1 : 0;
}

int main(int argc, char **argv)
{
    if (argc >= 3 && strcmp(argv[1], "mc") == 0) {
        return monte_carlo(atoi(argv[2]));
    }
    if (argc >= 3 && strcmp(argv[1], "sutcsv") == 0) {
        const scenario_t *sc = find(argv[2]);
        if (!sc || sc->mode != MODE_SUT) {
            fprintf(stderr, "SUT senaryosu degil: %s (sut_specific, sut_kinematic, sut_no_angle)\n", argv[2]);
            return 2;
        }
        sim_params_t p;
        sim_default_params(&p);
        sc->setup(&p);
        result_t r;
        printf("t,alt_m,pressure_mbar,acc_x,acc_y,acc_z,ang_x,ang_y,ang_z,expected_status\n");
        g_sutcsv = stdout;
        run(sc, &p, &r, 0, NULL);
        return r.pass ? 0 : 1;
    }
    if (argc >= 3 && (strcmp(argv[1], "-v") == 0 || strcmp(argv[1], "csv") == 0)) {
        const scenario_t *sc = find(argv[2]);
        if (!sc) {
            fprintf(stderr, "bilinmeyen senaryo: %s\n", argv[2]);
            return 2;
        }
        sim_params_t p;
        sim_default_params(&p);
        sc->setup(&p);
        result_t r;
        if (strcmp(argv[1], "csv") == 0) {
            printf("t,h_true,v_true,h_est,v_est,baro_h,tilt_true,tilt_est,state,status,health,v_imu\n");
            run(sc, &p, &r, 0, stdout);
        } else {
            printf("%s: %s\n", sc->name, sc->desc);
            run(sc, &p, &r, 1, NULL);
            print_result(sc, &r);
        }
        return r.pass ? 0 : 1;
    }

    int fails = 0;
    printf("Sarge uçuş algoritması — senaryo testleri\n\n");
    for (size_t i = 0; i < N_SCEN; i++) {
        sim_params_t p;
        sim_default_params(&p);
        scenarios[i].setup(&p);
        result_t r;
        run(&scenarios[i], &p, &r, 0, NULL);
        print_result(&scenarios[i], &r);
        if (!r.pass) {
            fails++;
        }
    }
    printf("\n%zu senaryo, %d başarısız\n", N_SCEN, fails);
    return fails ? 1 : 0;
}
