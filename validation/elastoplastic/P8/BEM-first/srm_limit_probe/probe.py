"""Bounded diagnostic trials from archived, physically re-certified SRM paths."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
from threadpoolctl import threadpool_limits

REPO = Path(__file__).resolve().parents[5]
sys.path.insert(0, str(REPO / "source/elastic_bem_unified"))

from elasticbem.elastoplastic import CoupledState, NonlinearError
from elasticbem.constitutive_mc import PlasticState
from elasticbem.srm_continuation import boundary_control, displacement_trial
from elasticbem.strength_reduction import SRMFrame, SRMState, StrengthReduction


def diagnostic(solver, state, row):
    """Slope of the saved increment's discrete equation at fixed previous history."""
    problem = solver.problem
    frame = state.current
    previous = state.frames[-2].coupled
    q = problem.plastic_vector(frame.coupled.plastic_states)
    F = frame.strength_factor
    with solver._strength(F):
        residual, _, _, tangent = problem.reduced_residual(q, 1., previous, jacobian=True)
    singular = np.linalg.svd(tangent, compute_uv=False)
    sensitivities = []
    for h in (1e-5, 5e-6, 2.5e-6):
        with solver._strength(F+h):
            plus = problem.reduced_residual(q, 1., previous)[0]
        with solver._strength(F-h):
            minus = problem.reduced_residual(q, 1., previous)[0]
        dfd = (plus-minus)/(2*h)
        bordered = np.block([[tangent, dfd[:, None]], [row @ problem.Zp, 0.]])
        try:
            result = np.linalg.solve(bordered, np.r_[np.zeros(problem.np), -1/problem.length])
        except np.linalg.LinAlgError:
            sensitivities.append(dict(strength_step=h, status="SINGULAR_BORDER"))
        else:
            sensitivities.append(dict(strength_step=h, dF_per_m_down=float(result[-1]),
                                      strength_left_right_difference=float(np.linalg.norm(
                                          (plus-residual)/h-(residual-minus)/h))))
    return dict(F=F, residual_infinity=float(np.max(abs(residual))),
                sigma_min=float(singular[-1]), sigma_max=float(singular[0]),
                tangents=sensitivities)


def restore_terminal(solver, archive):
    """Check the full archive integrity and freshly certify its final two frames."""
    if archive.get("version") != 1 or archive.get("signature") != solver.signature:
        raise ValueError("Archived SRM identity changed")
    frames = []
    for i, raw in enumerate(archive["frames"]):
        data = raw["coupled"]
        state = CoupledState(data["signature"], data["boundary_unknown"],
                             tuple(PlasticState.from_dict(x) for x in data["plastic_states"]),
                             tuple(data["factors"]))
        solver.problem._check_parent(state)
        if (data.get("version") != 1 or state.fingerprint() != data["fingerprint"]
                or len(state.factors) != i or any(x.step != i for x in state.plastic_states)):
            raise ValueError("Archived frame fingerprint or step count changed")
        frame = SRMFrame(raw["strength_factor"], raw["kind"], state)
        if i:
            previous = frames[-1]
            if state.factors[:-1] != previous.coupled.factors:
                raise ValueError("Archived load history does not extend its parent")
            if frame.kind == "gravity":
                valid = (previous.kind != "strength" and frame.strength_factor == previous.strength_factor
                         and previous.coupled.factor < state.factor <= 1.)
            elif frame.kind == "strength":
                valid = (state.factor == previous.coupled.factor == 1.
                         and previous.strength_factor < frame.strength_factor)
            else:
                valid = False
            if not valid:
                raise ValueError("Invalid archived gravity or strength-reduction order")
        elif (frame.kind != "initial" or frame.strength_factor != solver.initial_strength_factor
              or state.fingerprint() != solver.problem.initial_state().fingerprint()):
            raise ValueError("Archived virgin state changed")
        frames.append(frame)
    state = SRMState(solver.signature, tuple(frames))
    if state.fingerprint() != archive["fingerprint"]:
        raise ValueError("Archived SRM path fingerprint changed")
    for frame in frames[-2:]:
        with solver._strength(frame.strength_factor):
            solver.problem.restore(frame.coupled.to_dict())
    return state


def run(args):
    source = args.input.resolve()
    model = json.loads((source/"input.json").read_text(encoding="utf-8"))
    archive = json.loads((source/"accepted.json").read_text(encoding="utf-8"))
    model["nonlinear"]["point_workers"] = args.workers
    args.out.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    result = dict(status="UNDETERMINED", Fs=None, mode=args.mode, increment=args.increment,
                  from_previous=args.from_previous, workers=args.workers, attempts=[],
                  checkpoint_policy="archived integrity plus final two fresh physical certificates"
                  if args.terminal_checkpoint else "full fresh physical re-certification",
                  revision=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip(),
                  input_directory=str(source.relative_to(REPO) if source.is_relative_to(REPO) else source),
                  input_sha256={name: hashlib.sha256((source/name).read_bytes()).hexdigest()
                                for name in ("input.json", "accepted.json")})
    def save():
        result["seconds"] = time.monotonic()-start
        path = args.out/"report.json"
        temporary = path.with_suffix(".tmp")
        temporary.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
        temporary.replace(path)

    def log(event):
        print(json.dumps(event, allow_nan=False), flush=True)
        save()

    save()
    with threadpool_limits(1):
        solver = StrengthReduction(model, archive["frames"][0]["strength_factor"])
        log(dict(stage="assembled", seconds=time.monotonic()-start))
        # restore checks hashes, path ordering and independently certifies every frame.
        state = restore_terminal(solver, archive) if args.terminal_checkpoint else solver.restore(archive)
        problem = solver.problem
        result["restored_frames"] = len(state.frames)
        result["archived_F"] = state.current.strength_factor
        result["archived_fingerprint"] = state.fingerprint()
        log(dict(stage="restored", F=state.current.strength_factor, seconds=time.monotonic()-start))
        if args.mode in ("displacement", "tangent"):
            region = problem.regions[0]
            mesh = region["mesh"]
            u, _ = problem.boundary_fields(state.current.coupled)
            exposed = ~region["mask"][:, 1]
            crest = exposed & np.isclose(mesh.x[:, 1], mesh.vertices[:, 1].max())
            choices = np.flatnonzero(crest)
            point = (np.asarray(args.point) if args.point is not None
                     else mesh.x[choices[np.argmin(u[0][choices, 1])]])
            row, control = boundary_control(problem, region["name"], point, 1)
            result["control"] = control
            if args.mode == "tangent":
                for j in range(max(2, len(state.frames)-args.steps+1), len(state.frames)+1):
                    entry = diagnostic(solver, SRMState(solver.signature, state.frames[:j]), row)
                    result["attempts"].append(entry)
                    log(dict(stage="diagnostic", **entry))
                result["status"] = "DISCRETE_TANGENT_DIAGNOSTIC"
                save()
                return
        if args.from_previous:
            state = SRMState(solver.signature, state.frames[:-1])
        result["starting_F"] = state.current.strength_factor
        result["starting_fingerprint"] = state.fingerprint()
        step = args.increment
        for _ in range(args.steps):
            if time.monotonic()-start >= args.seconds:
                result["status"] = "BUDGET_STOP"
                break
            before = state.fingerprint()
            F = state.current.strength_factor
            if args.mode == "displacement":
                previous_u = problem.length*float(row@state.current.coupled.boundary_unknown)
                target = previous_u-step
            else:
                target = F+step
            attempt = dict(from_F=F, target=target, increment=step)
            try:
                if args.mode == "displacement":
                    trial = displacement_trial(solver, state, control["region"], point, 1, target,
                                               strength_guess=F, maxiter=24)
                else:
                    trial = solver.trial_strength(target, state)
                state = solver.commit(state, trial)
            except NonlinearError as exc:
                if state.fingerprint() != before:
                    raise RuntimeError("A rejected trial changed the accepted parent") from exc
                detail = dict(exc.report)
                candidate = detail.pop("candidate", None)
                if candidate is not None:
                    (args.out/"turning_candidate.json").write_text(json.dumps(candidate)+"\n")
                attempt.update(code=exc.code, diagnostics=detail, parent_preserved=True)
                result["attempts"].append(attempt)
                log(dict(stage="rejected", **attempt))
                if exc.code == "STRENGTH_TURNING_CANDIDATE":
                    result["status"] = "CERTIFIED_DISCRETE_TURNING_CANDIDATE"
                    break
                step /= 2
                continue
            attempt.update(code="ACCEPTED", report=trial.report, accepted_F=state.current.strength_factor)
            result["attempts"].append(attempt)
            (args.out/"accepted.json").write_text(json.dumps(state.to_dict())+"\n")
            log(dict(stage="accepted", F=state.current.strength_factor, target=target))
        else:
            result["status"] = "TRIAL_SEQUENCE_FINISHED"
        result["last_accepted_F"] = state.current.strength_factor
        result["last_accepted_fingerprint"] = state.fingerprint()
        save()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--mode", choices=("strength", "displacement", "tangent"), required=True)
    parser.add_argument("--point", nargs=2, type=float)
    parser.add_argument("--from-previous", action="store_true")
    parser.add_argument("--terminal-checkpoint", action="store_true",
                        help="Run an exploratory probe with fresh physical checks of the last two archived states")
    parser.add_argument("--increment", type=float, default=.005)
    parser.add_argument("--steps", type=int, default=5)
    parser.add_argument("--workers", type=int, choices=range(1, 5), default=1)
    parser.add_argument("--seconds", type=float, default=600.)
    args = parser.parse_args()
    if args.steps < 1 or not np.isfinite([args.increment, args.seconds]).all() or min(args.increment, args.seconds) <= 0:
        parser.error("Positive trial count, finite increment and time budget required")
    try:
        run(args)
    except Exception as error:
        path = args.out/"report.json"
        if path.exists():
            result = json.loads(path.read_text())
            result.update(status="DIAGNOSTIC_UNRESOLVED", Fs=None,
                          error_type=type(error).__name__, error=str(error))
            path.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
        raise
