"""Photochem 0.9.3 coupled climate-photochemistry with HAZE OPTICS in the climate model.

Subclass of CoupledPhotochemistryClimate. The climate model is built with the haze particles (HCaer1-3 and any other non-condensing reaction particles with optical
properties) in its species file and with 'particle-xs' opacities enabled (Titan-tholin Mie optics from the mechanism file). At every coupling iteration, after the
photochemistry step, the photochemical haze number-density and radius profiles are passed to the climate model with set_particle_density_and_radii before the
radiative-convective solve. Number density = particle abundance (condensed-material molecule equivalents / cm3) / Photochem's molecules_per_particle (verified in
haze_climate_test/verify_haze_units.py). Haze enters the climate only; stellar flux, tropopause handling and everything else are as in the standard coupled mode."""
import numpy as np, yaml
import photochem.extensions.coupled as cp

class HazeCoupled(cp.CoupledPhotochemistryClimate):
    def __init__(self, mechanism_file, settings_file, flux_file, *args, **kwargs):
        dat = yaml.safe_load(open(mechanism_file))
        parts = [{k: p[k] for k in ("name", "composition", "density", "optical-properties", "optical-type") if k in p}
                 for p in dat["particles"] if p.get("formation") == "reaction" and p.get("optical-properties", "none") != "none"]
        self._haze_parts = parts
        opac = {'k-distributions': True, 'CIA': True, 'rayleigh': True, 'photolysis-xs': True, 'water-continuum': 'MT_CKD',
                'particle-xs': [{'name': p['name'], 'data': p['optical-properties']} for p in parts]}
        o_sp, o_se = cp.climate.species_file_for_climate, cp.climate.settings_file_for_climate
        cp.climate.species_file_for_climate = lambda **kw: o_sp(particles=parts, **kw)
        cp.climate.settings_file_for_climate = lambda **kw: o_se(opacities=opac, **kw)
        try:
            super().__init__(mechanism_file, settings_file, flux_file, *args, **kwargs)
        finally:
            cp.climate.species_file_for_climate, cp.climate.settings_file_for_climate = o_sp, o_se

    def _set_haze_in_climate(self):
        pc, c = self.pc, self.c
        sol = pc.mole_fraction_dict(); P = sol["pressure"]
        names = list(pc.dat.species_names); usol = np.array(pc.wrk.usol); mpp = np.array(pc.wrk.molecules_per_particle)
        rad_all = np.array(pc.var.particle_radius)
        nd = np.empty((P.size, len(c.particle_names))); rad = np.empty_like(nd)
        for j, n in enumerate(c.particle_names):
            i = names.index(n)
            nd[:, j] = usol[i] / mpp[i]
            r = rad_all[i] if rad_all.ndim >= 1 and rad_all.shape[0] > i else rad_all
            rad[:, j] = np.broadcast_to(np.asarray(r, float), (P.size,)) if np.ndim(r) <= 1 else np.asarray(r)[:P.size]
        c.set_particle_density_and_radii(P, np.maximum(nd, 1e-300), rad)

    def _climate_inputs_from_photochem(self, coupling):
        inputs = super()._climate_inputs_from_photochem(coupling)
        self._set_haze_in_climate()
        return inputs
