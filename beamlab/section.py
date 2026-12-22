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


def layered(width_m: float, layers):
    """A stack of layers bonded through the thickness, bending about its own neutral axis.

    The Limits say a layered element is missing: the element takes an EI and a mass per metre, so a
    beam whose material changes along its length is a beam this package solves, while one bonded
    through the thickness is not - because its EI is not either layer's, it is the sum about a neutral
    axis that sits wherever the stiffness puts it.

        ybar = sum E_i b t_i y_i / sum E_i b t_i
        EI   = sum E_i (b t_i^3 / 12 + b t_i (y_i - ybar)^2)

    ``layers`` runs bottom to top as ``(thickness_m, material)``, where a material is one of the
    module's dicts or anything with ``E_pa`` and ``density_kg_m3``. One layer is the rectangle it
    describes and two equal layers are the thick rectangle of the same total depth, which is what the
    checks use to say this is the ordinary section law and not a new one.
    """
    if width_m <= 0 or not layers:
        raise ValueError("a layered section needs a width and at least one layer")
    ys, stiff, mass, y0 = 0.0, 0.0, 0.0, 0.0
    for thickness_m, material in layers:
        if thickness_m <= 0:
            raise ValueError("every layer needs a positive thickness")
        e_pa, rho = material["E_pa"], material["density_kg_m3"]
        ys += e_pa * width_m * thickness_m * (y0 + thickness_m / 2.0)
        stiff += e_pa * width_m * thickness_m
        mass += rho * width_m * thickness_m
        y0 += thickness_m
    ybar = ys / stiff
    ei, y = 0.0, 0.0
    for thickness_m, material in layers:
        e_pa = material["E_pa"]
        centroid = y + thickness_m / 2.0
        ei += e_pa * (width_m * thickness_m ** 3 / 12.0
                      + width_m * thickness_m * (centroid - ybar) ** 2)
        y += thickness_m
    total = sum(t for t, _ in layers)
    area = width_m * total
    return {"area_m2": area, "I_m4": ei, "EI_pa_m4": ei, "mass_per_m": mass,
            "neutral_axis_m": ybar, "depth_m": total,
            "density_kg_m3": mass / area if area else 0.0}


def circle(diameter_m: float, density_kg_m3: float = 2700.0):
    if diameter_m <= 0:
        raise ValueError("a section needs positive dimensions")
    area = math.pi * diameter_m ** 2 / 4.0
    second_moment = math.pi * diameter_m ** 4 / 64.0
    return {"area_m2": area, "I_m4": second_moment, "density_kg_m3": density_kg_m3,
            "mass_per_m": density_kg_m3 * area,
            "section_modulus_m3": second_moment / (diameter_m / 2.0)}


#: aluminium, the default: 2700 kg/m3 and 69 GPa
#: 6061-T6. Yield 276 MPa is ASM MatWeb's typical tensile yield for the temper; the modulus and
#: density are the usual handbook pair and are what every table in this package uses.
ALUMINIUM = {"E_pa": 69.0e9, "density_kg_m3": 2700.0, "yield_pa": 276.0e6}
#: structural steel to EN 10025-2 S275: 7850 kg/m3, 200 GPa, and 275 MPa minimum yield for plate up
#: to 16 mm, which is the grade's own name.
STEEL = {"E_pa": 200.0e9, "density_kg_m3": 7850.0, "yield_pa": 275.0e6}
#: titanium 6-4, annealed: 4430 kg/m3 and 110 GPa. Yield 830 MPa is ASM MatWeb's annealed tensile
#: yield; the modulus there is 114 GPa, and 110 is kept because it is what every table here uses.
TITANIUM = {"E_pa": 110.0e9, "density_kg_m3": 4430.0, "yield_pa": 830.0e6}

#: the three this package carries, by name
MATERIALS = {"aluminium": ALUMINIUM, "steel": STEEL, "titanium": TITANIUM}
