"""Frequency-specific provenance and scale separation for projected material response."""
from dataclasses import dataclass

@dataclass(frozen=True)
class MaterialResponse:
    delta_n_phys: complex
    boost_factor: float
    delta_n_required: complex
    model_validity: str
    provenance: str

    @property
    def delta_n_sim(self):
        return self.delta_n_phys*self.boost_factor

    @property
    def required_improvement(self):
        return abs(self.delta_n_required)/abs(self.delta_n_phys) if self.delta_n_phys else None

    def record(self):
        def parts(z): return {"real":float(z.real),"imag":float(z.imag)}
        return dict(delta_n_phys=parts(self.delta_n_phys),boost_factor=self.boost_factor,
                    delta_n_sim=parts(self.delta_n_sim),delta_n_required=parts(self.delta_n_required),
                    required_improvement=self.required_improvement,
                    ratio_status="defined" if self.delta_n_phys else "undefined_zero_physical_contrast",
                    model_validity=self.model_validity,provenance=self.provenance)
