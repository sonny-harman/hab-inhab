"""HazeCoupled with a chemistry step that checkpoints itself.

Photochem's _run_photochem() calls pc.find_steady_state(), one uninterruptible call that can take many minutes. On a machine that
restarts about hourly, a restart inside it throws the whole coupling iteration away. This subclass runs the same policy-managed
pathway (initialize_robust_stepper + repeated robust_step, which is what find_steady_state does) but saves the composition every
`ck_every` accepted steps to `ck_path`, tagged with `ck_tag` (the evaluation key and the number of coupling iterations already
finished). A relaunch that evaluates the same coupling iteration restarts the stepper from the saved composition and only
spends the remaining step budget. A restart from a saved composition loses the CVODE history (like a scheduled restart), nothing else.
"""
import os, pickle, time, numpy as np
from haze_coupled import HazeCoupled


class ChunkedHaze(HazeCoupled):
    ck_path = None          # file for the chemistry checkpoint (set by the caller)
    ck_tag = None           # identifies the coupling iteration being evaluated (set by the caller before each iterate())
    ck_every = 100          # accepted robust steps between checkpoints
    ck_log = None           # optional callable(str)

    def _ck_save(self, usol, steps):
        if self.ck_path is None: return
        try:
            with open(self.ck_path + ".tmp", "wb") as fh: pickle.dump(dict(tag=self.ck_tag, usol=usol, steps=steps), fh)
            os.replace(self.ck_path + ".tmp", self.ck_path)
        except Exception: pass

    def _run_photochem(self, inputs):
        pc = self.pc
        pc.destroy_stepper()
        pc.set_press_temp_edd_profile(**inputs['profile'])
        usol0, offset = np.array(pc.wrk.usol, dtype=float).copy(), 0
        try:
            with open(self.ck_path, "rb") as fh: ck = pickle.load(fh)
            if self.ck_tag is not None and ck["tag"] == self.ck_tag:
                usol0, offset = np.array(ck["usol"], dtype=float), int(ck["steps"])
                if self.ck_log: self.ck_log(f"  chemistry resumes from its checkpoint ({offset} steps already done)")
        except Exception: pass
        budget = pc.var.nsteps_before_giveup
        pc.var.nsteps_before_giveup = max(budget - offset, 1)
        try:
            pc.initialize_robust_stepper(usol0)
            n = 0
            while True:
                give_up, converged = pc.robust_step()
                n += 1
                if converged or give_up: break
                if n % self.ck_every == 0: self._ck_save(np.array(pc.wrk.usol, dtype=float).copy(), offset + int(pc.wrk.nsteps_total))
            steps = offset + int(pc.wrk.nsteps_total)
            return {
                'converged': bool(converged),
                'steps': steps,
                'integration_errors': pc.wrk.nerrors_total,
                'resync_failures': pc.wrk.n_resync_failures,
                'longdy': pc.wrk.longdy,
                'longdydt': pc.wrk.longdydt,
                'time': pc.wrk.tn,
                'step_limit_reached': steps >= budget,
            }
        finally:
            pc.var.nsteps_before_giveup = budget
            pc.destroy_stepper()
