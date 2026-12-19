"""Section properties for the two shapes a bracket actually uses.

A beam element needs two numbers: EI, the bending stiffness, and rho*A, the mass per length. Both
come from the section, and the section is where a bracket's design freedom lives - thickness costs
mass linearly and buys stiffness with its cube, which is the whole trade this package is about.
"""
import math


def rectangle(width_m: float, thickness_m: float, density_kg_m3: float = 2700.0):
    """A rectangular section bending about the axis through its width.

    ``width_m`` is the dimension along the bending axis (the height of the bracket's web), so the
    second moment is ``width * thickness^3 / 12`` and the thickness is the dimension that costs mass
    linearly and stiffness cubically.
    """
    if width_m <= 0 or thickness_m <= 0:
        raise ValueError("a section needs positive dimensions")
    area = width_m * thickness_m
    second_moment = width_m * thickness_m ** 3 / 12.0
    return {"area_m2": area, "I_m4": second_moment, "density_kg_m3": density_kg_m3,
            "mass_per_m": density_kg_m3 * area,
            "section_modulus_m3": second_moment / (thickness_m / 2.0)}


def circle(diameter_m: float, density_kg_m3: float = 2700.0):
    if diameter_m <= 0:
        raise ValueError("a section needs positive dimensions")
    area = math.pi * diameter_m ** 2 / 4.0
    second_moment = math.pi * diameter_m ** 4 / 64.0
    return {"area_m2": area, "I_m4": second_moment, "density_kg_m3": density_kg_m3,
            "mass_per_m": density_kg_m3 * area,
            "section_modulus_m3": second_moment / (diameter_m / 2.0)}


#: aluminium, the default: 2700 kg/m3 and 69 GPa
ALUMINIUM = {"E_pa": 69.0e9, "density_kg_m3": 2700.0}
#: steel: 7850 kg/m3 and 200 GPa
STEEL = {"E_pa": 200.0e9, "density_kg_m3": 7850.0}
#: titanium 6-4: 4430 kg/m3 and 110 GPa
TITANIUM = {"E_pa": 110.0e9, "density_kg_m3": 4430.0}

#: the three this package carries, by name
MATERIALS = {"aluminium": ALUMINIUM, "steel": STEEL, "titanium": TITANIUM}
