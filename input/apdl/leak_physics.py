"""Geometry and measured rheology used by the Fluent sweep and reference calculation."""

from collections import namedtuple
from math import pi

RADIUS_M = 0.011
LENGTH_M = 0.015
PRESSURE_PA = 20e6
TEMPERATURE_C = 40.0
SHEAR_VISCOSITY_FLOOR = 1e-6
TO_MICROLITERS_PER_MINUTE = 60e9
PRESSURE_GRADIENT = PRESSURE_PA / LENGTH_M
TARGET_UL_MIN = 0.1
GAPS_UM = [1, 1.5, 2, 3, 4, 4.25, 4.5, 4.75, 5, 5.25, 6, 7, 8, 10, 12, 15]

Material = namedtuple('Material', 'name density eta_ref c1 c2 transition_pa a n')
MATERIALS = {
    '4350': Material('lsr4350', 1120, 3390.73, 4.30, 428.92, 1940.72, 0.39, 0.35),
    '4370': Material('lsr4370', 1140, 27019.59, 70.80, 6861.20, 2139.14, 0.28, 0.27),
}


def carreau_constants(material):
    delta_t = TEMPERATURE_C - 25.0
    eta_zero = material.eta_ref * 10 ** (-material.c1 * delta_t / (material.c2 + delta_t))
    return eta_zero, eta_zero / material.transition_pa


def apparent_viscosity(shear_rate, material):
    eta_zero, time_constant = carreau_constants(material)
    eta_inf = SHEAR_VISCOSITY_FLOOR
    return eta_inf + (eta_zero - eta_inf) * (
        1 + (time_constant * shear_rate) ** material.a
    ) ** ((material.n - 1) / material.a)


def shear_rate_at_stress(stress, material):
    if stress == 0.0:
        return 0.0
    low = 0.0
    high = stress / carreau_constants(material)[0]
    while apparent_viscosity(high, material) * high < stress:
        high *= 2
    for iteration in range(42):
        mid = (low + high) / 2
        if apparent_viscosity(mid, material) * mid < stress:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def flow_for_slit(gap_um, material, n_intervals=128):
    gap_m = gap_um * 1e-6
    wall_stress = PRESSURE_GRADIENT * gap_m / 2
    total = 0.0
    for i in range(1, n_intervals):
        t = i / n_intervals
        total += (4 if i % 2 else 2) * t * shear_rate_at_stress(wall_stress * t, material)
    total += shear_rate_at_stress(wall_stress, material)
    flux = 2 * pi * RADIUS_M * gap_m ** 2 / 2 * total / (3 * n_intervals)
    return flux * TO_MICROLITERS_PER_MINUTE
