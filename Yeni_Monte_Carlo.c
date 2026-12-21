/**
 * @file    sim_model.c
 * @brief   PC uçuş simülatörü fizik + sensör modeli (bkz. sim_model.h).
 *          Yalnızca PC'de derlenir; fizik double, sensör çıktısı float'tır.
 */
#include "sim_model.h"
#include "fc_math.h"
#include <math.h>
#include <string.h>

#define G 9.80665

/* ------------------------------------------------------------ rastgele */
static uint32_t rng_state = 1u;

void sim_seed(uint32_t seed)
{
    rng_state = seed ? seed : 1u;
}

static uint32_t xorshift(void)
{
    uint32_t x = rng_state;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    rng_state = x;
    return x;
}

float sim_uniform(float lo, float hi)
{
    return lo + (hi - lo) * (float)((double)xorshift() / 4294967296.0);
}

float sim_gauss(void)
{
    double u1 = ((double)xorshift() + 1.0) / 4294967297.0;
    double u2 = (double)xorshift() / 4294967296.0;
    return (float)(sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2));
}

/* ------------------------------------------------------------ atmosfer */
static double isa_T(double h_msl) { return 288.15 - 0.0065 * h_msl; }
static double isa_p(double h_msl) { return 101325.0 * pow(1.0 - 2.25577e-5 * h_msl, 5.25588); }
static double isa_rho(double h_msl) { return isa_p(h_msl) / (287.05 * isa_T(h_msl)); }
static double isa_a(double h_msl) { return sqrt(1.4 * 287.05 * isa_T(h_msl)); }

static double cd_of_mach(double cd0, double m)
{
    if (m < 0.8) {
        return cd0;
    }
    if (m < 1.05) {
        return cd0 * (1.0 + 0.8 * (m - 0.8) / 0.25);
    }
    double k = (m - 1.05) / 0.5;
    return cd0 * (1.8 - 0.4 * (k > 1.0 ? 1.0 : k));
}

/* ------------------------------------------------------------ sensör kusurları */
static float acc_bias[3], gyro_bias[3];
static bool  stuck_have[2];
static float stuck_val[2];

void sim_default_params(sim_params_t *p)
{
    memset(p, 0, sizeof(*p));
    p->m_wet = 22.0f;
    p->m_dry = 18.5f;
    p->thrust_n = 2300.0f;
    p->burn_s = 3.4f;
    p->cd0 = 0.45f;
    p->diameter_m = 0.14f;
    p->cda_drogue = 0.45f;     /* ~25 m/s alçalma   */
    p->cda_main = 6.5f;        /* ~6-7 m/s alçalma  */
    p->rail_len_m = 6.0f;
    p->elev_deg = 85.0f;
    p->wind_ms = 4.0f;
    p->pad_msl_m = 950.0f;     /* Aksaray Tuz Gölü civarı */
    p->roll_dps = 90.0f;
    p->pad_wait_s = 8.0f;
    p->deploy_delay_s = 0.4f;
    p->seed = 12345u;

    p->acc_noise = 0.03f;
    p->acc_vib = 4.0f;
    p->gyro_noise = 0.002f;
    p->baro_noise_pa[0] = 2.5f;
    p->baro_noise_pa[1] = 3.5f;
    p->baro_offset_pa[0] = 40.0f;
    p->baro_offset_pa[1] = -65.0f;
    p->static_err_k = 0.005f;
    p->transonic_dp_pa = 900.0f;
    p->weather_drift_pa_s = 0.0f;

    for (int i = 0; i < 2; i++) {
        p->baro_dead_t[i] = -1e9f;
        p->baro_revive_t[i] = -1e9f;
        p->baro_stuck_t[i] = -1e9f;
        p->baro_jump_t[i] = -1e9f;
    }
    p->imu_dead_t = -1e9f;
    p->reset_t = -1e9f;
    p->knock_t = -1e9f;
}

/* Kullanılmayan alanlar -1e9 ile "yok" demektir. */
static bool active(float t_evt, double t) { return t_evt > -1e8f && t >= t_evt; }

void sim_init(sim_state_t *s, const sim_params_t *p)
{
    memset(s, 0, sizeof(*s));
    sim_seed(p->seed);
    s->t = -p->pad_wait_s;
    s->theta = (float)((90.0 - p->elev_deg) * M_PI / 180.0);
    s->mass = p->m_wet;
    s->phase = 0;
    s->apogee_h = 0.0;
    s->drogue_open_t = s->main_open_t = 1e9;
    s->drogue_cmd_t = s->main_cmd_t = 1e9;
    s->landed_t = 1e9;
    for (int i = 0; i < 3; i++) {
        acc_bias[i] = 0.15f * sim_gauss();
        gyro_bias[i] = 1.0f * FC_DEG2RAD * sim_gauss();
    }
    stuck_have[0] = stuck_have[1] = false;
}

static double thrust_at(const sim_params_t *p, double t)
{
    if (t < 0.0 || t > p->burn_s) {
        return 0.0;
    }
    if (t < 0.05) {
        return p->thrust_n * t / 0.05;
    }
    if (t > p->burn_s - 0.2) {
        return p->thrust_n * (p->burn_s - t) / 0.2;
    }
    return p->thrust_n;
}

static double wrap_pi(double a)
{
    while (a > M_PI) {
        a -= 2.0 * M_PI;
    }
    while (a < -M_PI) {
        a += 2.0 * M_PI;
    }
    return a;
}

void sim_step(sim_state_t *s, const sim_params_t *p, double dt)
{
    const double t = s->t;
    const double area = M_PI * 0.25 * p->diameter_m * p->diameter_m;
    const double hm = p->pad_msl_m + (s->h > 0.0 ? s->h : 0.0);
    const double rho = isa_rho(hm);

    /* --- paraşüt açılışları --- */
    if (s->drogue_cmd && s->drogue_open_t > 1e8) {
        s->drogue_open_t = s->drogue_cmd_t + p->deploy_delay_s;
    }
    if (s->main_cmd && s->main_open_t > 1e8) {
        s->main_open_t = s->main_cmd_t + p->deploy_delay_s;
    }
    /* Yedek (ana UKB): bizim kart emir vermezse */
    if (s->apogee_t > 0.0 && s->drogue_open_t > 1e8 && t > s->apogee_t + 1.5) {
        s->drogue_open_t = t;
    }
    if (s->phase >= 3 && s->main_open_t > 1e8 && s->vh < 0.0 && s->h < 480.0) {
        s->main_open_t = t;
    }

    double T = thrust_at(p, t);
    if (t >= 0.0 && t <= p->burn_s) {
        s->mass = (float)(p->m_wet - (p->m_wet - p->m_dry) * (t / p->burn_s));
    } else if (t > p->burn_s) {
        s->mass = p->m_dry;
    }
    const double m = s->mass;

    double vax = s->vx - p->wind_ms, vah = s->vh;
    double va = sqrt(vax * vax + vah * vah);
    s->mach = (float)(va / isa_a(hm));
    s->qdyn = (float)(0.5 * rho * va * va);
    double cda = cd_of_mach(p->cd0, s->mach) * area;
    if (t >= s->drogue_open_t) {
        double k = (t - s->drogue_open_t) / 0.5;
        cda += p->cda_drogue * (k > 1.0 ? 1.0 : k);
        if (s->phase < 3) {
            s->phase = 3;
        }
    }
    if (t >= s->main_open_t) {
        double k = (t - s->main_open_t) / 1.0;
        cda += p->cda_main * (k > 1.0 ? 1.0 : k);
        if (s->phase < 4) {
            s->phase = 4;
        }
    }
    double D = 0.5 * rho * va * va * cda;

    double ax = 0.0, ah = 0.0;
    double th_prev = s->theta;

    switch (s->phase) {
    case 0: /* rampada */
        if (T > m * G * cos(s->theta)) {
            s->phase = 1;
            s->ignition_t = t;
        }
        break;
    case 1: { /* rayda: hareket ray yönünde kısıtlı */
        double along = (T - D) / m - G * cos(s->theta);
        if (along < 0.0 && s->vh <= 0.0) {
            along = 0.0;
        }
        ax = along * sin(s->theta);
        ah = along * cos(s->theta);
        double sx = s->x, sh = s->h;
        if (sqrt(sx * sx + sh * sh) >= p->rail_len_m) {
            s->phase = 2;
        }
        break;
    }
    default: { /* serbest uçuş / paraşütle iniş */
        double nx = sin(s->theta), nh = cos(s->theta);
        double dx = (va > 1e-3) ? -vax / va : 0.0, dh = (va > 1e-3) ? -vah / va : 0.0;
        ax = (T * nx + D * dx) / m;
        ah = (T * nh + D * dh) / m - G;
        /* Burun yönü: paraşütsüz iken hava-göreli hıza döner (dinamik basınç
         * düştükçe yavaşlar); paraşütle salınım yapar. */
        double target, tau;
        if (s->phase >= 3) {
            target = (150.0 + 25.0 * sin(2.0 * M_PI * 0.4 * t)) * M_PI / 180.0;
            tau = 0.6;
        } else {
            target = atan2(vax, vah);
            double qd = s->qdyn > 1.0f ? (double)s->qdyn : 1.0;
            tau = 0.12 * sqrt(3000.0 / qd);
            if (tau < 0.12) {
                tau = 0.12;
            }
            if (tau > 2.0) {
                tau = 2.0;
            }
        }
        s->theta = (float)(s->theta + wrap_pi(target - s->theta) * (dt / tau));
        break;
    }
    }

    if (s->phase == 5) {
        ax = ah = 0.0;
    }

    s->vx += ax * dt;
    s->vh += ah * dt;
    s->x += s->vx * dt;
    s->h += s->vh * dt;
    s->ax = ax;
    s->ah = ah;
    s->theta_rate = (float)((s->theta - th_prev) / dt);
    if (s->phase >= 1 && s->phase < 5) {
        s->roll = (float)fmod(s->roll + p->roll_dps * M_PI / 180.0 * dt, 2.0 * M_PI);
    }

    if (s->phase >= 2 && s->h > s->apogee_h) {
        s->apogee_h = s->h;
        s->apogee_t = t;
    }
    if (s->phase >= 2 && s->h <= 0.0 && s->vh < 0.0) {
        s->h = 0.0;
        s->vx = s->vh = 0.0;
        s->ax = s->ah = 0.0;
        s->theta = (float)(M_PI / 2.0);
        s->theta_rate = 0.0f;
        s->phase = 5;
        s->landed_t = t;
    }
    s->t = t + dt;
}

/* ------------------------------------------------------------ tutum */
static quat_t qaxis(int axis, float ang)
{
    quat_t q = { cosf(0.5f * ang), 0.0f, 0.0f, 0.0f };
    float sn = sinf(0.5f * ang);
    if (axis == 0) {
        q.x = sn;
    } else if (axis == 1) {
        q.y = sn;
    } else {
        q.z = sn;
    }
    return q;
}

static quat_t true_q(const sim_state_t *s)
{
    float alpha = (float)(M_PI / 2.0) - s->theta;
    return q_mul(qaxis(1, alpha), qaxis(0, s->roll));
}

void sim_true_quat(const sim_state_t *s, float q[4])
{
    quat_t r = true_q(s);
    q[0] = r.w;
    q[1] = r.x;
    q[2] = r.y;
    q[3] = r.z;
}

float sim_true_tilt_deg(const sim_state_t *s)
{
    return fabsf(s->theta) * FC_RAD2DEG;
}

void sim_sense(const sim_state_t *s, const sim_params_t *p, sim_sensors_t *o, bool want_baro)
{
    memset(o, 0, sizeof(*o));
    const double t = s->t;
    const quat_t q = true_q(s);

    /* --- IMU --- */
    o->imu_valid = !active(p->imu_dead_t, t);
    if (o->imu_valid) {
        vec3_t f_ned = v3((float)s->ax, 0.0f, (float)(-s->ah - G));
        vec3_t f_b = q_rotate_inv(q, f_ned);
        float roll_rate = (s->phase >= 1 && s->phase < 5) ? p->roll_dps * FC_DEG2RAD : 0.0f;
        vec3_t w_a = v3(0.0f, -s->theta_rate, 0.0f);
        vec3_t w_b = v3_add(q_rotate_inv(qaxis(0, s->roll), w_a), v3(roll_rate, 0.0f, 0.0f));
        float vib = (s->phase >= 1 && t <= p->burn_s) ? p->acc_vib : 0.0f;
        /* Eksen dışı IMU: merkezcil ivme w x (w x r), r = (0, imu_r_m, 0) */
        vec3_t r_imu = v3(0.0f, p->imu_r_m, 0.0f);
        vec3_t w_x_r = v3(w_b.y * r_imu.z - w_b.z * r_imu.y, w_b.z * r_imu.x - w_b.x * r_imu.z,
                          w_b.x * r_imu.y - w_b.y * r_imu.x);
        vec3_t cen = v3(w_b.y * w_x_r.z - w_b.z * w_x_r.y, w_b.z * w_x_r.x - w_b.x * w_x_r.z,
                        w_b.x * w_x_r.y - w_b.y * w_x_r.x);
        f_b = v3_add(f_b, cen);
        float f[3] = { f_b.x, f_b.y, f_b.z };
        float w[3] = { w_b.x, w_b.y, w_b.z };
        if (active(p->knock_t, t) && t < p->knock_t + p->knock_ms * 0.001f) {
            f[0] += p->knock_g * (float)G;
        }
        const float amax = 16.0f * (float)G, wmax = 2000.0f * FC_DEG2RAD;
        for (int i = 0; i < 3; i++) {
            o->acc[i] = f[i] + acc_bias[i] + p->acc_noise * sim_gauss() + vib * sim_gauss();
            o->gyro[i] = w[i] + gyro_bias[i] + p->gyro_noise * sim_gauss();
            if (fabsf(o->acc[i]) > amax) {
                o->acc[i] = copysignf(amax, o->acc[i]);
                o->imu_sat = true;
            }
            if (fabsf(o->gyro[i]) > wmax) {
                o->gyro[i] = copysignf(wmax, o->gyro[i]);
                o->gyro_sat = true;
            }
        }
    }

    /* --- Barometreler --- */
    if (!want_baro) {
        return;
    }
    const double hm = p->pad_msl_m + s->h;
    double p_true = isa_p(hm) + p->weather_drift_pa_s * (t + p->pad_wait_s);
    double dp = -(double)p->static_err_k * s->qdyn;
    if (s->mach > 0.85f && s->mach < 1.15f) {
        dp -= p->transonic_dp_pa * sin(M_PI * (s->mach - 0.85) / 0.3);
    }
    for (int i = 0; i < 2; i++) {
        if (active(p->baro_dead_t[i], t) && !active(p->baro_revive_t[i], t)) {
            o->baro_valid[i] = false;
            continue;
        }
        double pi = p_true + dp + p->baro_offset_pa[i] + p->baro_noise_pa[i] * sim_gauss();
        if (active(p->baro_jump_t[i], t)) {
            pi += isa_p(hm + p->baro_jump_m[i]) - isa_p(hm);
        }
        if (active(p->baro_stuck_t[i], t)) {
            if (!stuck_have[i]) {
                stuck_have[i] = true;
                stuck_val[i] = (float)pi;
            }
            pi = stuck_val[i];
        }
        o->baro_valid[i] = true;
        o->baro_p[i] = (float)pi;
    }
}
