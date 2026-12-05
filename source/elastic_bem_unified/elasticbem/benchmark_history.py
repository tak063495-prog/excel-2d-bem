"""Fixed-support benchmark history diagnostics; no solver/state mutation."""
import numpy as np


def plastic_work_increment(cells,parent_states,candidate_states):
    """Backward-Euler sum of sigma_new:(epsilon_p_new-epsilon_p_old).

    Call only for matching fixed supports in accepted binding order. An
    endpoint sigma:epsilon_p is not a path dissipation for rotating flow.
    """
    if not len(cells)==len(parent_states)==len(candidate_states):
        raise ValueError('Matching fixed supports and point histories required.')
    return float(sum(cell.measure*np.sum(new.stress*(new.plastic_strain-old.plastic_strain))
                     for cell,old,new in zip(cells,parent_states,candidate_states)))
