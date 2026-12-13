#include <fstream>
#include <iostream>
#define _USE_MATH_DEFINES
#include <cmath>
#include <random>
#include <vector>
using namespace std;

std::mt19937 gen(std::random_device{}());
std::normal_distribution<double> distPos(0.0, 0.0015);
std::normal_distribution<double> distVel(0.0, 5000.0);
const double c = 299792458.0;
const double h_des = 0.015;
const double dgap = 0.012;

struct FourMomentum;
struct Vector3D
{
    double x;
    double y;
    double z;

    Vector3D(double x = 0.0, double y = 0.0, double z = 0.0) : x(x), y(y), z(z) {}
    Vector3D(const FourMomentum &p);

    Vector3D operator+(const Vector3D &v) const
    {
        return Vector3D(x + v.x, y + v.y, z + v.z);
    }

    Vector3D operator-(const Vector3D &v) const
    {
        return Vector3D(x - v.x, y - v.y, z - v.z);
    }

    Vector3D operator*(double escalar) const
    {
        return Vector3D(x * escalar, y * escalar, z * escalar);
    }

    double magnitudAlCuadrado() const
    {
        return (x * x) + (y * y) + (z * z);
    }

    Vector3D productoCruz(const Vector3D &v) const
    {
        return Vector3D(
            (y * v.z) - (z * v.y),
            (z * v.x) - (x * v.z),
            (x * v.y) - (y * v.x));
    }
};

inline Vector3D operator*(double escalar, const Vector3D &v)
{
    return Vector3D(v.x * escalar, v.y * escalar, v.z * escalar);
}

struct FourPosition
{
    double t;
    double x;
    double y;
    double z;
    FourPosition operator+(const FourPosition &r)
    {
        FourPosition resultado;
        resultado.t = this->t + r.t;
        resultado.x = this->x + r.x;
        resultado.y = this->y + r.y;
        resultado.z = this->z + r.z;
        return resultado;
    }
    double minkowskiInnerProduct() const
    {
        return (c * c * t * t) - (x * x + y * y + z * z);
    }
};
struct FourMomentum
{
    double E;
    double px;
    double py;
    double pz;

    FourMomentum(double E = 0, double px = 0, double py = 0, double pz = 0) : E(E), px(px), py(py), pz(pz)
    {
    }
    FourMomentum(double E, const Vector3D &p) : E(E), px(p.x), py(p.y), pz(p.z)
    {
    }

    FourMomentum operator+(const FourMomentum &p) const
    {
        FourMomentum resultado;
        resultado.E = this->E + p.E;
        resultado.px = this->px + p.px;
        resultado.py = this->py + p.py;
        resultado.pz = this->pz + p.pz;
        return resultado;
    }
    double minkowskiInnerProduct() const
    {
        return ((E * E) / (c * c)) - (px * px + py * py + pz * pz);
    }

    double restMass() const
    {
        double m = this->minkowskiInnerProduct();
        return (m > 0.0) ? std::sqrt(m) / c : 0.0;
    }
};

Vector3D::Vector3D(const FourMomentum &p) : x(p.px), y(p.py), z(p.pz) {}

struct BoostLorentz
{
    double bx;
    double by;
    double bz;
    double ganma;

    BoostLorentz(double vx, double vy, double vz) : bx(vx / c), by(vy / c), bz(vz / c)
    {
        ganma = 1 / sqrt(1 - (bx * bx + by * by + bz * bz));
    }
    BoostLorentz(const FourMomentum &p) : bx(p.px * c / p.E), by(p.py * c / p.E), bz(p.pz * c / p.E)
    {
        ganma = 1 / sqrt(1 - (bx * bx + by * by + bz * bz));
    }

    FourPosition transformFourPosition(const FourPosition &r) const
    {
        double b2 = bx * bx + by * by + bz * bz;
        if (b2 == 0.0)
            return r;

        double b_dot_r = bx * r.x + by * r.y + bz * r.z;
        double factor = (ganma - 1.0) / b2;

        FourPosition r_new;
        r_new.t = ganma * (r.t - b_dot_r / c);
        r_new.x = r.x + factor * b_dot_r * bx - ganma * bx * c * r.t;
        r_new.y = r.y + factor * b_dot_r * by - ganma * by * c * r.t;
        r_new.z = r.z + factor * b_dot_r * bz - ganma * bz * c * r.t;
        return r_new;
    }

    FourMomentum transformFourMomentum(const FourMomentum &p) const
    {
        double b2 = bx * bx + by * by + bz * bz;
        if (b2 == 0.0)
            return p;

        double b_dot_p = bx * p.px + by * p.py + bz * p.pz;
        double factor = (ganma - 1.0) / b2;

        FourMomentum p_new;
        p_new.E = ganma * (p.E - b_dot_p * c);
        p_new.px = p.px + factor * b_dot_p * bx - ganma * bx * (p.E / c);
        p_new.py = p.py + factor * b_dot_p * by - ganma * by * (p.E / c);
        p_new.pz = p.pz + factor * b_dot_p * bz - ganma * bz * (p.E / c);
        return p_new;
    }
};

Vector3D CampoMagnetico(const FourPosition &r, double B0, double r_max)
{
    double r2 = r.x * r.x + r.y * r.y;
    double rmax2 = r_max * r_max;
    if (r2 <= rmax2)
    {
        double n_indice = 0.003;
        double Bz = B0 * (1 - n_indice * (r2 / rmax2));
        double factor = (-2.0 * n_indice * B0 * r.z) / rmax2;
        return {r.x * factor, r.y * factor, Bz};
    }
    return {0, 0, 0};
}

Vector3D CampoElectrico(const FourPosition &r, double V0, double omegarf, double r_max)
{
    double r_actual = sqrt(r.x * r.x + r.y * r.y);
    if (r.x < dgap / 2 && r.x > -1 * dgap / 2 && r_actual <= r_max)
    {
        double E_max = V0 / dgap;
        double Ex = E_max * cos(omegarf * r.t);
        return {Ex, 0, 0};
    }
    return {0, 0, 0};
}

struct Particle
{
    int id;
    double restMass;
    double q;
    bool activa;
    FourPosition r;
    FourMomentum p;

    Particle(int id, double m, double q, double x0, double y0, double z0, double vx, double vy, double vz)
        : id(id), restMass(m), q(q), activa(true)
    {
        double v2 = vx * vx + vy * vy + vz * vz;
        double ganma = 1 / sqrt(1 - (v2 / (c * c)));
        this->r = {0.0, x0, y0, z0};
        this->p.E = ganma * restMass * c * c;
        this->p.px = ganma * restMass * vx;
        this->p.py = ganma * restMass * vy;
        this->p.pz = ganma * restMass * vz;
    }

    Particle(int id, double m, double q, FourPosition r0, FourMomentum p0)
        : id(id), restMass(m), r(r0), p(p0), q(q), activa(true) {};

    void step(double dt)
    {
        double factor = (c * c) / this->p.E;
        this->r.t += dt;
        this->r.x += this->p.px * factor * dt;
        this->r.y += this->p.py * factor * dt;
        this->r.z += this->p.pz * factor * dt;
    }

    void integradorBoris(double omegarf, double V0, double B0, double r_max, double dt)
    {
        Vector3D E_actual = CampoElectrico(this->r, V0, omegarf, r_max);
        FourMomentum p_minus = this->p + FourMomentum{0, this->q * E_actual * dt * (0.5)};
        double ganma = sqrt(1 + (Vector3D(p_minus).magnitudAlCuadrado() / pow(this->restMass * c, 2)));
        Vector3D k = this->q * CampoMagnetico(this->r, B0, r_max) * dt * (1.0 / (2.0 * ganma * this->restMass));
        Vector3D s = 2.0 * k * (1.0 / (1 + k.magnitudAlCuadrado()));
        FourMomentum p_auxiliar = p_minus + FourMomentum(0, Vector3D(p_minus).productoCruz(k));
        FourMomentum p_rotado = p_minus + FourMomentum(0, Vector3D(p_auxiliar).productoCruz(s));
        this->p = p_rotado + FourMomentum{0, this->q * E_actual * dt * (0.5)};
        this->p.E = sqrt(pow(this->restMass * c * c, 2) + Vector3D(this->p).magnitudAlCuadrado() * c * c);
        this->step(dt);
        if (sqrt(pow(this->r.x, 2) + pow(this->r.y, 2)) >= r_max || !(this->r.z > -h_des && this->r.z <= h_des))
        {
            this->activa = false;
        }
    }
};

int main()
{
    double dt = 1e-10;
    double t_max = 2e-5;
    double m_proton = 1.6726219e-27;
    double q_proton = 1.6021766e-19;
    int id_proton = 1;
    double r_max = 0.175;
    double V0 = 10000.0;
    double B0 = 1.011;
    double B_promedio = B0 * (1.0 - 0.003 / 2.0);
    double omegarf = (q_proton * B_promedio) / m_proton;
    double periodoRF = (2.0 * M_PI) / omegarf;
    std::uniform_real_distribution<double> distTiempo(0.0, periodoRF);

    size_t N0 = 50000;
    vector<Particle> poblacion;
    poblacion.reserve(N0);
    for (size_t i = 0; i < N0; i++)
    {
        poblacion.emplace_back(
            id_proton, m_proton, q_proton,
            distPos(gen), distPos(gen), distPos(gen), // x0, y0, z0
            distVel(gen), distVel(gen), distVel(gen)  // vx, vy, vz
        );
        poblacion.back().r.t = distTiempo(gen);
    }
    ofstream archivoCurva("trayectoria.csv");
    archivoCurva << "t,x,y,z\n";
// Reparte los N0 protones entre los 12 hilos de tu Ryzen 5
#pragma omp parallel for schedule(dynamic)
    for (size_t i = 0; i < poblacion.size(); i++)
    {
        double t_local = 0.0;
        while (t_local <= t_max && poblacion[i].activa)
        {
            poblacion[i].integradorBoris(omegarf, V0, B0, r_max, dt);

            // Solo el hilo al que le toque la partícula 0 escribe en el archivo (sin conflictos)
            if (i == 0)
            {
                archivoCurva << poblacion[i].r.t << "," << poblacion[i].r.x << "," << poblacion[i].r.y << "," << poblacion[i].r.z << "\n";
            }
            t_local += dt;
        }
    }
    archivoCurva.close();

    ofstream archivoHaz("haz_salida.csv");
    archivoHaz << "id,extraida,radio_m,z_m,energia_MeV\n";

    int totalExtraidas = 0;
    double sumaEnergiaMeV = 0.0;

    for (size_t i = 0; i < poblacion.size(); i++)
    {
        double r_final = sqrt(pow(poblacion[i].r.x, 2) + pow(poblacion[i].r.y, 2));

        // Energía cinética K = E_total - E_reposo, convertida de Joules a MeV
        double energia_J = poblacion[i].p.E - (poblacion[i].restMass * c * c);
        double energia_MeV = energia_J / 1.602176634e-13;

        // Verificamos si alcanzó el borde de extracción de 17.5 cm
        int extraida = (r_final >= r_max) ? 1 : 0;

        if (extraida == 1)
        {
            totalExtraidas++;
            sumaEnergiaMeV += energia_MeV;
        }

        archivoHaz << i << "," << extraida << "," << r_final << "," << poblacion[i].r.z << "," << energia_MeV << "\n";
    }

    archivoHaz.close();
}