"""Compare two time steps for an inert periodic box / 惰性周期盒的双步长对照。"""
from common import BLUE, ORANGE, panels, parser, report, require, table
import numpy as np
import openmm as mm
from openmm import unit as u

N, MASS, SIGMA, EPSILON = 64, 39.95, 0.34, 1.0
TEMP, R = 110.0, 0.008314462618
SEED, STRIDE_FS, END_FS = 731, 20, 1000
DOF = 3 * N - 3
ENERGY = u.kilojoule_per_mole


def check_spacing(x, box):
    # Minimum image, including particles across a face. / 跨盒面的最近镜像也要检查。
    delta = x[:, None, :] - x[None, :, :]
    delta -= box * np.rint(delta / box)
    pairs = np.linalg.norm(delta, axis=2)[np.triu_indices(len(x), 1)]
    require(np.all(np.isfinite(pairs)) and pairs.min() > 0.9 * SIGMA,
            "overlap or non-finite position")
    return float(pairs.min())


def build(box, cutoff, seed=SEED):
    require(1.7 <= box <= 2.0, "box must be 1.7 to 2.0 nm")
    require(0.72 <= cutoff < box / 2, "need 0.72 nm <= cutoff < box/2")
    coords = np.indices((4, 4, 4)).reshape(3, -1).T + 0.5
    coords = coords * (box / 4) + np.random.default_rng(seed).uniform(-0.02, 0.02, (N, 3))
    nearest = check_spacing(coords, box)

    system = mm.System()
    system.setDefaultPeriodicBoxVectors(*(mm.Vec3(*row) * u.nanometer
                                         for row in box * np.eye(3)))
    lj = mm.NonbondedForce()
    lj.setNonbondedMethod(lj.CutoffPeriodic)
    lj.setCutoffDistance(cutoff * u.nanometer)
    lj.setUseSwitchingFunction(True)
    lj.setSwitchingDistance(0.8 * cutoff * u.nanometer)
    lj.setUseDispersionCorrection(False)
    for _ in coords:
        system.addParticle(MASS * u.dalton)
        lj.addParticle(0, SIGMA * u.nanometer, EPSILON * ENERGY)
    system.addForce(lj)
    return system, coords, nearest


def context(system, integrator):
    platform = mm.Platform.getPlatformByName("CPU")
    return mm.Context(system, integrator, platform, {"Threads": "1"})


def prepare(system, coords, seed=SEED):
    integrator = mm.LangevinMiddleIntegrator(TEMP * u.kelvin, 5 / u.picosecond,
                                            1 * u.femtosecond)
    integrator.setRandomNumberSeed(seed)
    ctx = context(system, integrator)
    ctx.setPositions(coords * u.nanometer)
    mm.LocalEnergyMinimizer.minimize(ctx, 10 * ENERGY / u.nanometer, 150)
    ctx.setVelocitiesToTemperature(TEMP * u.kelvin, seed + 1)
    integrator.step(1000)
    state = ctx.getState(positions=True, velocities=True)
    x = state.getPositions(asNumpy=True).value_in_unit(u.nanometer)
    v = state.getVelocities(asNumpy=True).value_in_unit(u.nanometer / u.picosecond)
    # Equal masses, remove translation once. / 等质量粒子，扣掉整体平移。
    return x, v - v.mean(axis=0)


def production(system, x, v, dt, folder):
    # Velocity Verlet keeps x and v at the same time. / 速度 Verlet 让位置和速度同步。
    integrator = mm.CustomIntegrator(dt * u.femtosecond)
    integrator.addComputePerDof("v", "v+0.5*dt*f/m")
    integrator.addComputePerDof("x", "x+dt*v")
    integrator.addComputePerDof("v", "v+0.5*dt*f/m")
    ctx = context(system, integrator)
    ctx.setPositions(x * u.nanometer)
    ctx.setVelocities(v * u.nanometer / u.picosecond)
    rows, frames = [], []
    for fs in range(0, END_FS + 1, STRIDE_FS):
        if fs:
            integrator.step(STRIDE_FS // dt)
        state = ctx.getState(positions=True, energy=True, enforcePeriodicBox=True)
        frame = state.getPositions(asNumpy=True).value_in_unit(u.nanometer)
        pe = state.getPotentialEnergy().value_in_unit(ENERGY)
        ke = state.getKineticEnergy().value_in_unit(ENERGY)
        temp = 2 * ke / (DOF * R)
        require(np.isfinite(frame).all() and np.isfinite([ke, pe, temp]).all(),
                "non-finite trajectory or energy")
        frames.append(frame)
        rows.append(dict(dt_fs=dt, stride_steps=STRIDE_FS // dt,
                         time_ps=state.getTime().value_in_unit(u.picosecond),
                         potential_kJ_mol=pe, kinetic_kJ_mol=ke,
                         total_kJ_mol=pe + ke, temperature_K=temp,
                         platform=ctx.getPlatform().getName()))

    table(folder / f"dt{dt}.csv", rows)
    np.save(folder / f"dt{dt}_nm.npy", frames)
    return rows


def assess(rows):
    difference = np.array([r["total_kJ_mol"] for r in rows]) - rows[0]["total_kJ_mol"]
    temp = np.array([r["temperature_K"] for r in rows])
    # Scale against initial kinetic energy, even if E_total is near zero.
    # 用初始动能归一化，避免总能量接近零时失真。
    require(rows[0]["kinetic_kJ_mol"] > 0, "initial kinetic energy must be positive")
    excursion = float(np.max(np.abs(difference)) / rows[0]["kinetic_kJ_mol"])
    require(excursion < 0.01, "energy excursion >= 1% of initial kinetic energy")
    require(np.all((temp > 0.25 * TEMP) & (temp < 3 * TEMP)), "temperature out of range")
    return dict(mean_K=float(temp.mean()), end_dE_kJ_mol=float(difference[-1]),
                max_dE_over_K0=excursion)


def main():
    p = parser(__doc__)
    p.add_argument("--box-nm", type=float, default=1.8)
    p.add_argument("--cutoff-nm", type=float, default=0.84)
    p.add_argument("--dt-fs", type=int, choices=(2, 4, 5, 10), default=4)
    args = p.parse_args()
    system, coords, nearest = build(args.box_nm, args.cutoff_nm)
    x, v = prepare(system, coords)
    folder = args.out / "md"
    folder.mkdir(parents=True, exist_ok=True)
    np.savez(folder / "start.npz", x_nm=x, v_nm_ps=v)
    result = dict(box_nm=args.box_nm, cutoff_nm=args.cutoff_nm, min_nm=nearest,
                  seed=SEED, target_K=TEMP, platform="CPU", stride_fs=STRIDE_FS)
    fig, (left, right) = panels("01    /    One starting state, two time steps")
    for dt, color in ((1, BLUE), (args.dt_fs, ORANGE)):
        rows = production(system, x, v, dt, folder)
        result[f"dt{dt}"] = assess(rows)
        t = [r["time_ps"] for r in rows]
        left.plot(t, [r["total_kJ_mol"] - rows[0]["total_kJ_mol"] for r in rows],
                  color=color, label=f"{dt} fs")
        right.plot(t, [r["temperature_K"] for r in rows], color=color,
                   linestyle="-" if dt == 1 else "--")
    left.set(title="Total energy change", xlabel="Time (ps)", ylabel="E(t) − E(0) (kJ/mol)")
    left.legend(ncols=2)
    right.set(title="Kinetic temperature", xlabel="Time (ps)", ylabel="Temperature (K)")
    fig.savefig(folder / "md.png", dpi=145)
    report(folder, result)


if __name__ == "__main__":
    main()
