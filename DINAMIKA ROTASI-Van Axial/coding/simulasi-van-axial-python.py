"""Studi dinamika rotasi motor induksi WEG 1.5 kW (model mekanik tereduksi).

PENTING: ini bukan model elektromagnetik dq penuh dan bukan model motor-kipas
terpasang. Kurva torsi-kecepatan merupakan interpolasi linear sederhana dari
titik datasheet yang tersedia. Torsi breakdown hanya dilaporkan, tidak dipakai
karena datasheet yang tersedia tidak memberikan kecepatan pada titik tersebut.
"""
from pathlib import Path
import csv
import json
import numpy as np
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent
RESULTS = BASE / "results"
RESULTS.mkdir(exist_ok=True)

# ---------------------------------------------------------------------------
# PARAMETER DARI DATASHEET WEG IE3 1.5 kW, product code 13002622
# ---------------------------------------------------------------------------
P_RATED_W = 1500.0              # W
POLES = 4                       # poles
FREQUENCY_HZ = 50.0             # Hz
RATED_VOLTAGE_LOW_V = 230.0     # V, line-line
RATED_VOLTAGE_HIGH_V = 400.0    # V, line-line
RATED_CURRENT_LOW_A = 5.81      # A
RATED_CURRENT_HIGH_A = 3.34     # A
RATED_SPEED_RPM = 1450.0        # rpm
RATED_TORQUE_NM = 9.88          # N m
LOCKED_ROTOR_TORQUE_PERCENT = 290.0  # % rated torque
BREAKDOWN_TORQUE_PERCENT = 320.0     # % rated torque
ROTOR_INERTIA_KGM2 = 0.0066     # kg m^2
EFFICIENCY_PERCENT = 85.3       # % at 100% load
POWER_FACTOR = 0.76             # at 100% load
MOTOR_MASS_KG = 24.3            # kg, approximate datasheet value

# ---------------------------------------------------------------------------
# ASUMSI / PENYEDERHANAAN MODEL (bukan data datasheet)
# ---------------------------------------------------------------------------
# Motor 4 kutub: n_sync = 120 f / poles. Ini hasil perhitungan dari data.
SYNC_SPEED_RPM = 120.0 * FREQUENCY_HZ / POLES

# Kurva torsi dibentuk dari titik yang tersedia:
# (0 rpm, locked-rotor torque), (rated rpm, rated torque), (sync rpm, 0 Nm).
# Interpolasi garis lurus adalah asumsi, bukan kurva pabrikan lengkap.
TORQUE_CURVE_RPM = np.array([0.0, RATED_SPEED_RPM, SYNC_SPEED_RPM])
TORQUE_CURVE_NM = np.array([
    RATED_TORQUE_NM * LOCKED_ROTOR_TORQUE_PERCENT / 100.0,
    RATED_TORQUE_NM,
    0.0,
])

# Torsi rugi mekanik dimodelkan sebagai B*omega.
# B = 0.002 N m s/rad adalah nilai ilustratif untuk menjaga model tetap
# sederhana dan menghasilkan titik operasi tanpa-beban sedikit di bawah
# kecepatan sinkron. Nilai sebenarnya tidak tersedia pada datasheet.
VISCOUS_FRICTION_B_NMS_RAD = 0.002

# Integrasi RK4
TIME_STEP_S = 0.001
SIMULATION_END_S = 10.0
STEADY_TOLERANCE_RPM = 0.5

# Sensitivitas: variasi hipotetis untuk melihat pengaruh parameter.
INERTIA_SCALE_CASES = [0.75, 1.0, 1.25]
TORQUE_SCALE_CASES = [0.90, 1.0, 1.10]


def motor_torque(rpm: float, torque_scale: float = 1.0) -> float:
    """Interpolasi linear kurva torsi perkiraan, dibatasi 0..n_sync."""
    rpm_clamped = float(np.clip(rpm, 0.0, SYNC_SPEED_RPM))
    return float(np.interp(rpm_clamped, TORQUE_CURVE_RPM, TORQUE_CURVE_NM)) * torque_scale


def derivatives(state, inertia, torque_scale):
    """state = [omega] (rad/s); model J*domega/dt = Tm - B*omega."""
    omega = max(0.0, float(state[0]))
    rpm = omega * 60.0 / (2.0 * np.pi)
    tm = motor_torque(rpm, torque_scale)
    tloss = VISCOUS_FRICTION_B_NMS_RAD * omega
    alpha = (tm - tloss) / inertia
    return np.array([alpha], dtype=float)


def rk4_step(state, dt, inertia, torque_scale):
    k1 = derivatives(state, inertia, torque_scale)
    k2 = derivatives(state + 0.5 * dt * k1, inertia, torque_scale)
    k3 = derivatives(state + 0.5 * dt * k2, inertia, torque_scale)
    k4 = derivatives(state + dt * k3, inertia, torque_scale)
    out = state + (dt / 6.0) * (k1 + 2*k2 + 2*k3 + k4)
    out[0] = max(0.0, out[0])
    return out


def simulate(inertia=ROTOR_INERTIA_KGM2, torque_scale=1.0):
    t = np.arange(0.0, SIMULATION_END_S + TIME_STEP_S, TIME_STEP_S)
    omega = np.zeros_like(t)
    alpha = np.zeros_like(t)
    tm = np.zeros_like(t)
    tloss = np.zeros_like(t)
    for i in range(1, len(t)):
        state = rk4_step(np.array([omega[i-1]]), TIME_STEP_S, inertia, torque_scale)
        omega[i] = state[0]
    rpm = omega * 60.0 / (2.0 * np.pi)
    for i in range(len(t)):
        tm[i] = motor_torque(rpm[i], torque_scale)
        tloss[i] = VISCOUS_FRICTION_B_NMS_RAD * omega[i]
        alpha[i] = (tm[i] - tloss[i]) / inertia
    energy = 0.5 * inertia * omega**2
    mechanical_power = tm * omega
    net_power = (tm - tloss) * omega
    return {
        "time_s": t, "omega_rad_s": omega, "speed_rpm": rpm,
        "angular_acceleration_rad_s2": alpha,
        "motor_torque_Nm": tm, "loss_torque_Nm": tloss,
        "rotational_energy_J": energy,
        "motor_mechanical_power_W": mechanical_power,
        "net_mechanical_power_W": net_power,
    }


def first_time_reaching(time, values, target):
    idx = np.where(values >= target)[0]
    return float(time[idx[0]]) if len(idx) else None


def save_csv(data, path):
    keys = list(data.keys())
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(keys)
        writer.writerows(zip(*(data[k] for k in keys)))


def main():
    data = simulate()
    n_ss = float(data["speed_rpm"][-1])
    t95 = first_time_reaching(data["time_s"], data["speed_rpm"], 0.95*n_ss)
    t90 = first_time_reaching(data["time_s"], data["speed_rpm"], 0.90*n_ss)

    save_csv(data, RESULTS / "baseline_simulation.csv")

    # Grafik 1: kecepatan terhadap waktu
    plt.figure(figsize=(9, 5))
    plt.plot(data["time_s"], data["speed_rpm"], label="Kecepatan rotor")
    plt.axhline(n_ss, linestyle="--", label=f"Kecepatan akhir model = {n_ss:.1f} rpm")
    plt.xlabel("Waktu (s)"); plt.ylabel("Kecepatan (rpm)")
    plt.title("Respons kecepatan rotor saat starting (model tanpa beban kipas)")
    plt.grid(True); plt.legend(); plt.tight_layout()
    plt.savefig(RESULTS / "01_speed_vs_time.png", dpi=160)

    # Grafik 2: torsi motor dan torsi rugi
    plt.figure(figsize=(9, 5))
    plt.plot(data["time_s"], data["motor_torque_Nm"], label="Torsi motor (perkiraan)")
    plt.plot(data["time_s"], data["loss_torque_Nm"], label="Torsi rugi (asumsi)")
    plt.xlabel("Waktu (s)"); plt.ylabel("Torsi (N m)")
    plt.title("Torsi motor dan torsi rugi selama starting")
    plt.grid(True); plt.legend(); plt.tight_layout()
    plt.savefig(RESULTS / "02_torque_vs_time.png", dpi=160)

    # Grafik 3: percepatan sudut
    plt.figure(figsize=(9, 5))
    plt.plot(data["time_s"], data["angular_acceleration_rad_s2"])
    plt.xlabel("Waktu (s)"); plt.ylabel("Percepatan sudut (rad/s²)")
    plt.title("Perubahan percepatan sudut rotor")
    plt.grid(True); plt.tight_layout()
    plt.savefig(RESULTS / "03_angular_acceleration.png", dpi=160)

    # Grafik 4: energi kinetik rotasi
    plt.figure(figsize=(9, 5))
    plt.plot(data["time_s"], data["rotational_energy_J"])
    plt.xlabel("Waktu (s)"); plt.ylabel("Energi kinetik rotasi (J)")
    plt.title("Energi kinetik rotasi rotor")
    plt.grid(True); plt.tight_layout()
    plt.savefig(RESULTS / "04_rotational_energy.png", dpi=160)

    # Sensitivitas momen inersia
    plt.figure(figsize=(9, 5))
    sens_rows = []
    for scale in INERTIA_SCALE_CASES:
        d = simulate(inertia=ROTOR_INERTIA_KGM2*scale)
        target = 0.95 * d["speed_rpm"][-1]
        t95_case = first_time_reaching(d["time_s"], d["speed_rpm"], target)
        plt.plot(d["time_s"], d["speed_rpm"], label=f"J = {scale:.2f} × Jdatasheet")
        sens_rows.append({"case":"inertia", "scale":scale,
                          "inertia_kgm2":ROTOR_INERTIA_KGM2*scale,
                          "torque_scale":1.0, "t95_s":t95_case,
                          "final_speed_rpm":float(d["speed_rpm"][-1])})
    plt.xlabel("Waktu (s)"); plt.ylabel("Kecepatan (rpm)")
    plt.title("Sensitivitas respons terhadap momen inersia")
    plt.grid(True); plt.legend(); plt.tight_layout()
    plt.savefig(RESULTS / "05_inertia_sensitivity.png", dpi=160)

    # Sensitivitas skala torsi
    plt.figure(figsize=(9, 5))
    for scale in TORQUE_SCALE_CASES:
        d = simulate(torque_scale=scale)
        target = 0.95 * d["speed_rpm"][-1]
        t95_case = first_time_reaching(d["time_s"], d["speed_rpm"], target)
        plt.plot(d["time_s"], d["speed_rpm"], label=f"Skala torsi = {scale:.2f}")
        sens_rows.append({"case":"torque_scale", "scale":scale,
                          "inertia_kgm2":ROTOR_INERTIA_KGM2,
                          "torque_scale":scale, "t95_s":t95_case,
                          "final_speed_rpm":float(d["speed_rpm"][-1])})
    plt.xlabel("Waktu (s)"); plt.ylabel("Kecepatan (rpm)")
    plt.title("Sensitivitas respons terhadap skala kurva torsi")
    plt.grid(True); plt.legend(); plt.tight_layout()
    plt.savefig(RESULTS / "06_torque_sensitivity.png", dpi=160)

    with (RESULTS / "sensitivity_results.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(sens_rows[0].keys()))
        writer.writeheader(); writer.writerows(sens_rows)

    derived = {
        "synchronous_speed_rpm": SYNC_SPEED_RPM,
        "synchronous_angular_speed_rad_s": SYNC_SPEED_RPM*2*np.pi/60,
        "locked_rotor_torque_Nm": RATED_TORQUE_NM*LOCKED_ROTOR_TORQUE_PERCENT/100,
        "breakdown_torque_Nm": RATED_TORQUE_NM*BREAKDOWN_TORQUE_PERCENT/100,
        "estimated_final_no_load_speed_rpm": n_ss,
        "time_to_90_percent_final_speed_s": t90,
        "time_to_95_percent_final_speed_s": t95,
        "final_rotational_energy_J": float(data["rotational_energy_J"][-1]),
        "final_motor_torque_Nm": float(data["motor_torque_Nm"][-1]),
        "final_assumed_loss_torque_Nm": float(data["loss_torque_Nm"][-1]),
        "model_scope": "mechanical reduced-order, no external fan load, not full dq electromagnetic model",
    }
    (RESULTS / "derived_results.json").write_text(json.dumps(derived, indent=2), encoding="utf-8")

    summary = f"""RINGKASAN SIMULASI DINAMIKA ROTASI MOTOR WEG\n\nProduk: WEG IE3 1.5 kW, product code 13002622\nMomen inersia rotor (datasheet): {ROTOR_INERTIA_KGM2:.4f} kg m^2\nTorsi nominal (datasheet): {RATED_TORQUE_NM:.2f} N m\nTorsi locked-rotor (hasil hitung dari 290%): {derived['locked_rotor_torque_Nm']:.2f} N m\nTorsi breakdown (hasil hitung dari 320%): {derived['breakdown_torque_Nm']:.2f} N m\nKecepatan sinkron (hasil hitung): {SYNC_SPEED_RPM:.1f} rpm\nKecepatan akhir model: {n_ss:.2f} rpm\nWaktu menuju 90% kecepatan akhir model: {t90}\nWaktu menuju 95% kecepatan akhir model: {t95}\nEnergi kinetik rotasi akhir: {derived['final_rotational_energy_J']:.2f} J\n\nBATASAN PENTING\n1. Model memakai kurva torsi-kecepatan interpolasi linear dari tiga titik; bukan kurva pabrikan lengkap.\n2. Torsi rugi viskos B*omega dengan B={VISCOUS_FRICTION_B_NMS_RAD} N m s/rad adalah asumsi ilustratif.\n3. Torsi breakdown dihitung besarnya, tetapi tidak dimasukkan ke kurva karena datasheet tidak memberi rpm saat breakdown torque.\n4. Tidak ada beban kipas, sehingga ini bukan simulasi motor-axial fan yang terpasang.\n5. Model ini bukan model elektromagnetik dq penuh; arus, fluks, dan transien listrik tidak dihitung.\n"""
    (RESULTS / "simulation_summary.txt").write_text(summary, encoding="utf-8")
    print(summary)
    print(f"Hasil disimpan di: {RESULTS}")
    plt.show()

if __name__ == "__main__":
    main()
