"""Independent SI material inputs for the documented reference specimens."""
from dataclasses import asdict, dataclass, replace
import math
from typing import Mapping


CLOTH_VOLUME_THICKNESS_M = 0.000318


@dataclass(frozen=True)
class StrainLimit:
	limit: float
	activation: float
	surface_stiffness_n_m: float

	def __post_init__(self) -> None:
		if not all(math.isfinite(value) for value in asdict(self).values()):
			raise ValueError("strain barrier parameters must be finite")
		if not 1 <= self.activation < self.limit or self.surface_stiffness_n_m <= 0:
			raise ValueError("strain barrier requires 1 <= activation < limit and positive surface stiffness")

	def volume_coefficient(self, thickness: float) -> float:
		if not math.isfinite(thickness) or thickness <= 0:
			raise ValueError("barrier reference thickness must be finite and positive")
		value = self.surface_stiffness_n_m / thickness
		if not math.isfinite(value):
			raise ValueError("strain barrier mapping exceeds floating-point range")
		return value

	def _normalized_strain(self, stretch: float) -> float:
		if not math.isfinite(stretch) or stretch <= 0 or stretch >= self.limit:
			raise ValueError("stretch must be finite, positive, and below the constitutive upper bound")
		return max(0.0, (stretch - self.activation) / (self.limit - self.activation))

	def energy_density(self, stretch: float) -> float:
		"""Upper-barrier contribution per rest area, in J/m^2."""
		z = self._normalized_strain(stretch)
		return -self.surface_stiffness_n_m * z*z * math.log1p(-z)

	def tension(self, stretch: float) -> float:
		"""Derivative of barrier energy with respect to one principal stretch."""
		z = self._normalized_strain(stretch)
		return self.surface_stiffness_n_m / (self.limit - self.activation) * (
			-2*z*math.log1p(-z) + z*z / (1-z))


def constitutive_from_profile(profile: Mapping[str, object]) -> StrainLimit | None:
	model = profile.get("constitutive_model", "elastic")
	if model == "elastic":
		if "strain_limiting" in profile:
			raise ValueError("elastic constitutive model cannot declare strain limiting")
		return None
	if model != "isotropic-strain-limited":
		raise ValueError(f"unsupported constitutive model: {model}")
	if profile.get("reference_family") == "cros-film-v1":
		raise ValueError("Cros film references must remain elastic")
	values = profile.get("strain_limiting")
	if not isinstance(values, dict):
		raise ValueError("strain-limited constitutive model requires a strain_limiting object")
	return StrainLimit(**values)


@dataclass(frozen=True)
class Material:
	surface_density_kg_m2: float
	reference_thickness_m: float
	membrane_stiffness_n_m: float
	poisson: float
	bending_rigidity_n_m: float
	contact_thickness_m: float
	contact_friction_coefficient: float = 0.0

	def __post_init__(self) -> None:
		for name, value in asdict(self).items():
			if not math.isfinite(value):
				raise ValueError(f"{name} must be finite")
			if name == "contact_friction_coefficient" and value < 0:
				raise ValueError("contact friction must be nonnegative")
			if name not in ("poisson", "contact_friction_coefficient") and value <= 0:
				raise ValueError(f"{name} must be positive")
		if not -1 < self.poisson < 0.5:
			raise ValueError("poisson must be between -1 and 0.5")
		try:
			derived = (self.density, self.youngs, self.bending_multiplier,
					   self.bending_rigidity_n_m / 6)
		except (OverflowError, ZeroDivisionError) as error:
			raise ValueError("material mapping exceeds floating-point range") from error
		if not all(math.isfinite(value) and value > 0 for value in derived):
			raise ValueError("derived material coefficients must be finite and positive")

	@property
	def density(self) -> float:
		return self.surface_density_kg_m2 / self.reference_thickness_m

	@property
	def youngs(self) -> float:
		return self.membrane_stiffness_n_m / self.reference_thickness_m

	@property
	def bending_multiplier(self) -> float:
		plate_b = self.membrane_stiffness_n_m * self.reference_thickness_m ** 2 / (
			12 * (1 - self.poisson ** 2))
		# The structured right-triangle hinge weights give three times the plate
		# coefficient in cylindrical bending; the strip refinement test verifies this.
		return self.bending_rigidity_n_m / (3 * plate_b)

	def metadata(self, strain_limit: StrainLimit | None = None) -> dict[str, object]:
		result = {
			**asdict(self), "density_kg_m3": self.density,
			"membrane_youngs_pa": self.youngs,
			"bending_multiplier": self.bending_multiplier,
			"effective_hinge_k_n_m": self.bending_rigidity_n_m / 6,
			"hinge_normalization": "structured right triangles; cylindrical energy factor 3",
			"membrane_energy": "C-IPC isotropic plane-stress Neo-Hookean",
			"extension_barrier_coefficient": 0,
			"contact_friction_coefficient": self.contact_friction_coefficient,
			"bending_reference": "flat", "uncalibrated": True,
			"constitutive_model": "elastic",
		}
		if strain_limit is not None:
			native = native_material(self, strain_limit)
			result.update({
				"constitutive_model": "isotropic-strain-limited",
				"membrane_energy": "compliant isotropic Neo-Hookean plus coupled upper singular-value barrier",
				"extension_barrier_coefficient": strain_limit.volume_coefficient(native.reference_thickness_m),
				"native_reference_thickness_m": native.reference_thickness_m,
				"density_kg_m3": native.density, "membrane_youngs_pa": native.youngs,
				"bending_multiplier": native.bending_multiplier,
				"reference_thickness_role": "input normalization; native cloth volume thickness fixed to source cotton reference so adaptive surface stiffness stays invariant",
				"extension_barrier_units": "Pa; energy weighted by rest triangle area times reference thickness",
				"extension_limit": strain_limit.limit, "extension_activation": strain_limit.activation,
				"strain_barrier_surface_stiffness_n_m": strain_limit.surface_stiffness_n_m,
				"lower_strain_barrier": False, "split_strain_limiting": False,
				"membrane_stiffness_role": "numerical base compliance; not a measured nylon tensile modulus",
			})
		return result


def native_material(material: Material, strain_limit: StrainLimit | None) -> Material:
	# Native near-bound adaptation caps a volumetric coefficient. Fix its
	# normalization so changing an input thickness cannot change the surface law.
	return replace(material, reference_thickness_m=CLOTH_VOLUME_THICKNESS_M) if strain_limit else material


def from_profile(profile: Mapping[str, object],
				 overrides: Mapping[str, float | None] | None = None) -> Material:
	constitutive_from_profile(profile)
	values = profile.get("material")
	if not isinstance(values, dict):
		raise ValueError("reference profile requires a material object")
	material = Material(**values)
	changes = {key: value for key, value in (overrides or {}).items() if value is not None}
	material = replace(material, **changes)
	if profile.get("reference_family") == "cros-film-v1" and (
		"poisson" in changes and "bending_rigidity_n_m" not in changes):
		material = replace(material, bending_rigidity_n_m=material.youngs *
			material.reference_thickness_m ** 3 / (12 * (1 - material.poisson ** 2)))
	return material


def initialize(sim, material: Material, *, gravity: bool = True,
			   contact: bool = True, activation_distance: float | None = None,
			   strain_limit: StrainLimit | None = None) -> None:
	from JGSL import Vector2d, Vector3d
	if activation_distance is None:
		activation_distance = material.contact_thickness_m / 4
	if not math.isfinite(activation_distance) or activation_distance <= 0:
		raise ValueError("contact activation distance must be finite and positive")
	native = native_material(material, strain_limit)
	sim.gravity = Vector3d(0, -9.80665 if gravity else 0, 0)
	sim.initialize(native.density, native.youngs, native.poisson,
				   native.reference_thickness_m, 0)
	sim.bendingStiffMult = native.bending_multiplier
	for i in range(len(sim.edgeInfo)):
		hinge = sim.edgeInfo[i]
		sim.edgeInfo[i] = Vector3d(0, hinge[1], hinge[2])
	sim.kappa_s = Vector2d(0, 0)
	if strain_limit is not None:
		sim.kappa_s = Vector2d(strain_limit.volume_coefficient(native.reference_thickness_m), 0)
		sim.s = Vector2d(strain_limit.limit, 0)
		sim.sHat = Vector2d(strain_limit.activation, 1)
		sim.split = False
	sim.withCollision = contact
	sim.mu = material.contact_friction_coefficient
	sim.initialize_OIPC(activation_distance, material.contact_thickness_m)


def exclude_fixed_obstacle_gravity(sim, indices: range) -> None:
	"""Keep the backend's auxiliary obstacle diagonal, but remove external gravity."""
	# Upstream factors the full mass matrix before eliminating fixed degrees of freedom.
	# Physical fabric mass diagnostics must exclude these fixed obstacle vertices.
	for vertex in indices:
		for axis in range(3):
			dof = 3 * vertex + axis
			sim.bodyForce[dof] = 0.0
