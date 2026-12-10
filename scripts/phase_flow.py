"""Non-Newtonian thin-film solver for the three shaft phases and STEP screw groove.

SI units in the fluid solver. Axial velocity is positive toward the seal outlet.
The Carreau-Yasuda cards are those used in the stationary MAPDL benchmark.
"""
import math
from collections import namedtuple

import numpy as np

from leak_physics import MATERIALS, carreau_constants


RADIUS = 0.011
LIP_LENGTH = .015
CIRCUMFERENCE = 2 * math.pi * RADIUS
PRESSURE = 20e6
SHOT_M3 = 38e-6
STROKE = SHOT_M3 / (math.pi * RADIUS ** 2)
RPM = 200.0
SPEED = 0.100
OMEGA = RPM * 2 * math.pi / 60
TO_UL_MIN = 60e9
FEED_TIME = 7.0
SCREW_ROOT = .009
SCREW_TIP = .0115
SCREW_LEAD = .028
SCREW_LAND = .003
SCREW_AXIAL_LENGTH = .3278
SCREW_DEPTH = SCREW_TIP - SCREW_ROOT
SCREW_ANGLE = math.atan2(SCREW_LEAD, math.pi * (SCREW_TIP + SCREW_ROOT))
SCREW_WIDTH = (SCREW_LEAD - SCREW_LAND) * math.cos(SCREW_ANGLE)
SCREW_LENGTH = SCREW_AXIAL_LENGTH / math.sin(SCREW_ANGLE)

Phase = namedtuple('Phase', 'name speed_axial omega duration')
PHASES = (
    Phase('feed', 0.0, -OMEGA, FEED_TIME),
    Phase('injection', -SPEED, 0.0, STROKE / SPEED),
    Phase('return', SPEED, -OMEGA, STROKE / SPEED),
)


def motion_rows(feed_time=FEED_TIME, feed_rpm=RPM, injection_speed=SPEED,
                return_rpm=RPM, return_speed=SPEED, stroke=STROKE):
    phases = [
        ('feed', 0.0, feed_rpm, feed_time),
        ('injection', -injection_speed, 0.0, stroke / injection_speed),
        ('return', return_speed, return_rpm, stroke / return_speed),
    ]
    rows = []
    for name, speed, rpm, duration in phases:
        turns = rpm * duration / 60
        axial = speed * duration
        circumferential = CIRCUMFERENCE * turns
        rows.append(dict(phase=name, axial_velocity_mm_s=1000 * speed, rotation_rpm=rpm,
                         duration_s=duration, axial_displacement_mm=1000 * axial,
                         turns=turns, circumferential_slip_m=circumferential,
                         sliding_m=math.hypot(axial, circumferential)))
    return rows


class Film:
    def __init__(self, grade, quadrature=48):
        self.material = MATERIALS[grade]
        self.eta_zero, self.lam = carreau_constants(self.material)
        self.a, self.n = self.material.a, self.material.n
        self.nodes, self.weights = np.polynomial.legendre.leggauss(quadrature)
        self.nodes = (self.nodes + 1) * .5
        self.weights *= .5

    def viscosity(self, shear):
        f = (self.lam * shear) ** self.a
        eta = 1e-6 + (self.eta_zero - 1e-6) * (1 + f) ** ((self.n - 1) / self.a)
        tangent = eta + (eta - 1e-6) * (self.n - 1) * f / (1 + f)
        return eta, tangent

    def strain(self, stress):
        magnitude = np.linalg.norm(stress, axis=1)
        sense = stress / np.maximum(magnitude, 1e-70)[:, None]
        lo = np.zeros_like(magnitude)
        hi = np.maximum(magnitude / self.eta_zero, 1e-10)
        for _ in range(50):
            below = self.viscosity(hi)[0] * hi < magnitude
            if not np.any(below):
                break
            hi[below] *= 4
        gamma = .5 * (lo + hi)
        for _ in range(48):
            eta, tangent = self.viscosity(gamma)
            err = eta * gamma - magnitude
            if np.all(np.abs(err) < 5e-12 * np.maximum(magnitude, 1.0)):
                break
            lo = np.where(err < 0, gamma, lo)
            hi = np.where(err > 0, gamma, hi)
            candidate = gamma - err / tangent
            acceptable = (candidate >= lo) & (candidate <= hi)
            gamma = np.where(acceptable, candidate, .5 * (lo + hi))
        eta, tangent = self.viscosity(gamma)
        derivative = ((1 / eta)[:, None, None] * np.eye(2) +
                      (1 / tangent - 1 / eta)[:, None, None] * sense[:, :, None] * sense[:, None, :])
        return stress / eta[:, None], derivative

    def profile(self, gap, lower, upper, drive=(0., 0.), cross_blocked=False):
        """Prescribe Δp/L in axial and cross directions. Optionally solve for zero cross flux."""
        lower, upper = np.asarray(lower, float), np.asarray(upper, float)
        unit_gradient = np.asarray(drive, float) * gap
        mean_shear = (upper - lower) / gap
        shape = .5 - self.nodes
        w = self.weights
        eta, _ = self.viscosity(np.linalg.norm(mean_shear))
        center = np.append(mean_shear * eta, 0.0) if cross_blocked else mean_shear * eta
        if cross_blocked:
            center[2] = -6 * eta * (upper[1] + lower[1]) / gap

        def evaluate(unknowns):
            d = unit_gradient.copy()
            if cross_blocked:
                d[1] = unknowns[2]
            shear, compliance = self.strain(unknowns[:2] + shape[:, None] * d)
            velocity = lower + gap * np.einsum('i,ij->j', w * (1 - self.nodes), shear)
            residual = gap * (w @ shear - mean_shear)
            jac = gap * np.einsum('i,ijk->jk', w, compliance)
            if cross_blocked:
                direct = gap * np.einsum('i,ij->j', w * shape, compliance[:, :, 1])
                across = gap * np.einsum('i,ij->j', w * (1 - self.nodes), compliance[:, 1, :])
                across_drive = gap * np.sum(w * (1 - self.nodes) * shape * compliance[:, 1, 1])
                jac = np.block([[jac, direct[:, None]], [across[None, :], np.array([[across_drive]])]])
                residual = np.append(residual, velocity[1])
            return velocity, residual, jac, shear, d

        for _ in range(45):
            velocity, residual, jac, shear, d = evaluate(center)
            err = np.linalg.norm(residual)
            if err < 2e-10:
                wall = np.vstack((center[:2] + .5 * d, center[:2] - .5 * d))
                return velocity, d / gap, wall, float(np.max(np.linalg.norm(shear, axis=1)))
            delta = np.linalg.solve(jac, residual)
            step = 1.0
            for _ in range(24):
                trial = center - step * delta
                if np.linalg.norm(evaluate(trial)[1]) < err:
                    center = trial
                    break
                step /= 2
            else:
                raise RuntimeError('Thin-film wall-velocity iteration stalled')
        raise RuntimeError('Thin-film wall velocities did not converge')

    def uniform(self, gap_um, phase, pressure=PRESSURE):
        gap = gap_um * 1e-6
        lower = (phase.speed_axial, phase.omega * RADIUS)
        velocity, _, stresses, shear = self.profile(gap, lower, (0, 0), (pressure / LIP_LENGTH, 0))
        return CIRCUMFERENCE * gap * velocity[0] * TO_UL_MIN, stresses, shear

    def groove(self, phase, back_pressure):
        barrel_velocity = -phase.omega * SCREW_TIP
        barrel_translation = -phase.speed_axial
        sine, cosine = math.sin(SCREW_ANGLE), math.cos(SCREW_ANGLE)
        along = barrel_velocity * cosine + barrel_translation * sine
        across = -barrel_velocity * sine + barrel_translation * cosine
        velocity, gradients, stresses, shear = self.profile(
            SCREW_DEPTH, (0., 0.), (along, across),
            (-back_pressure / SCREW_LENGTH, 0.), cross_blocked=True)
        return dict(groove_along_wall_m_s=along, groove_cross_wall_m_s=across,
                    groove_flow_ml_s=SCREW_WIDTH * SCREW_DEPTH * velocity[0] * 1e6,
                    transverse_flux_m_s=velocity[1], transverse_gradient_mpa_per_m=gradients[1] * 1e-6,
                    max_wall_stress_kpa=np.max(np.linalg.norm(stresses, axis=1)) * .001,
                    max_shear_s_1=shear)

    def approximate_variable(self, gap_m, dz_m, phase, pressure=PRESSURE):
        """Full-annulus series estimate with locally linearized axial conductance."""
        if np.min(gap_m) <= 0:
            raise ValueError('Cut-off path must be resolved before fluid integration')
        speed = np.array((phase.speed_axial, RADIUS * phase.omega))
        shear = speed[None, :] / gap_m[:, None]
        eta, tangent = self.viscosity(np.linalg.norm(shear, axis=1))
        norm_sq = float(speed @ speed)
        fraction_axial = speed[0] ** 2 / norm_sq if norm_sq else 0.0
        inverse_visc = (1 - fraction_axial) / eta + fraction_axial / tangent
        resist = 12 * dz_m / (CIRCUMFERENCE * gap_m ** 3 * inverse_visc)
        drag_q = .5 * CIRCUMFERENCE * gap_m * speed[0]
        q = (pressure + resist @ drag_q) / sum(resist)
        pressure_profile = np.r_[pressure, pressure - np.cumsum(resist * (q - drag_q))]
        return q * TO_UL_MIN, pressure_profile


    def series(self, gaps, lengths, phase, pressure=PRESSURE):
        """Solve the nonlinear wall/no-slip and common mass-flow constraints in series."""
        gaps, lengths = np.asarray(gaps, float), np.asarray(lengths, float)
        if np.min(gaps) <= 0 or np.min(lengths) <= 0:
            raise ValueError('Series requires a connected film with positive lengths and clearances')
        w = self.weights
        shape = .5 - self.nodes
        weighted_velocity = w * (1 - self.nodes)
        matrix = np.zeros((len(self.nodes), 2, 3))
        matrix[:, 0, 0] = matrix[:, 1, 1] = 1
        matrix[:, 0, 2] = shape
        speed = np.asarray((phase.speed_axial, RADIUS * phase.omega))
        gap = gaps[:, None]
        approx_flow, approx_pressure = self.approximate_variable(gaps, lengths, phase, pressure)
        flow = (approx_flow / TO_UL_MIN) / CIRCUMFERENCE
        center = -(speed[None, :] / gap) * self.viscosity(np.linalg.norm(speed) / gap)[0]
        normal_drop = (approx_pressure[:-1] - approx_pressure[1:]) * gaps / lengths
        state = np.c_[center, normal_drop]
        count, count_nodes = len(gaps), len(self.nodes)

        def evaluate(unknowns, current_flow):
            stress = np.einsum('nij,ej->eni', matrix, unknowns)
            gamma, tangent = self.strain(stress.reshape(-1, 2))
            gamma = gamma.reshape(count, count_nodes, 2)
            derivative = np.einsum('enij,njk->enik', tangent.reshape(count, count_nodes, 2, 2), matrix)
            wall_residual = gap * np.einsum('n,eni->ei', w, gamma) + speed
            mean_residual = speed[0] + gaps * np.einsum('n,en->e', weighted_velocity, gamma[:, :, 0]) - current_flow / gaps
            wall_jac = gaps[:, None, None] * np.einsum('n,enik->eik', w, derivative)
            mean_jac = gap * np.einsum('n,enk->ek', weighted_velocity, derivative[:, :, 0, :])
            return np.c_[wall_residual, mean_residual], np.concatenate((wall_jac, mean_jac[:, None, :]), axis=1), gamma

        sensitivity = np.c_[np.zeros((count, 2)), 1 / gaps]
        for _ in range(32):
            residual, jac, gamma = evaluate(state, flow)
            misfit = np.max(abs(residual))
            pressure_misfit = np.sum(state[:, 2] * lengths / gaps) - pressure
            if misfit < 1e-9 and abs(pressure_misfit) < .02:
                p = np.r_[pressure, pressure - np.cumsum(state[:, 2] * lengths / gaps)]
                return flow * CIRCUMFERENCE * TO_UL_MIN, p, np.max(np.linalg.norm(gamma, axis=2))
            correction = np.linalg.solve(jac, np.stack((residual, sensitivity), axis=2))
            dstate, derivative = correction[:, :, 0], correction[:, :, 1]
            increment = (np.sum(dstate[:, 2] * lengths / gaps) - pressure_misfit) / np.sum(derivative[:, 2] * lengths / gaps)
            step = 1.0
            scale = max(abs(speed).max(), .01)
            error = misfit / scale + abs(pressure_misfit) / pressure
            for _ in range(20):
                trial = state - step * dstate + step * derivative * increment
                trial_flow = flow + step * increment
                trial_error = np.max(abs(evaluate(trial, trial_flow)[0])) / scale
                trial_error += abs(np.sum(trial[:, 2] * lengths / gaps) - pressure) / pressure
                if trial_error < error:
                    state, flow = trial, trial_flow
                    break
                step /= 2
            else:
                raise RuntimeError('Nonlinear series solver stalled')
        raise RuntimeError('Nonlinear series did not converge')


if __name__ == '__main__':
    for grade in MATERIALS:
        film = Film(grade)
        for phase in PHASES:
            print(grade, phase.name, 'uniform/gap2', film.uniform(2, phase)[0],
                  'groove/no backpressure', film.groove(phase, 0)['groove_flow_ml_s'])
