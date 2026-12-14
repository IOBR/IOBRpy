"""Nelder-Mead with the adaptive log barrier used by R's stats::constrOptim."""

import numpy as np

# Both paths must use the same stopping rules and barrier parameters.
_MAX_EVALUATIONS = 500
_MAX_OUTER = 100
_RELTOL = np.sqrt(np.finfo(float).eps)
_MU = 1e-4
_INFEASIBLE = 1e35


def _converged(penalty, previous):
    return abs(penalty - previous) < (0.001 + abs(penalty)) * 1e-5


def _nelder_mead(loss, start):
    """Use stats::optim's simplex, reduction rule and evaluation budget."""
    dimensions = start.size
    step = 0.1 * np.max(np.abs(start)) or 0.1
    vertices = np.tile(start, (dimensions + 1, 1))
    vertices[1:] += np.eye(dimensions) * step
    scores = np.empty(len(vertices))
    scores[0] = loss(start)
    evaluations = 1
    tolerance = _RELTOL * (abs(scores[0]) + _RELTOL)
    last_shrink_size = dimensions * step * 10
    best = 0
    refresh = True

    while evaluations <= _MAX_EVALUATIONS:
        if refresh:
            for j, vertex in enumerate(vertices):
                if j != best:
                    scores[j] = loss(vertex)
            evaluations += dimensions
            refresh = False
        # Resolve ties in favour of the incumbent best vertex.
        lowest = scores.argmin()
        if scores[lowest] < scores[best]:
            best = lowest
        worst = scores.argmax()
        if scores[worst] <= scores[best] + tolerance:
            return vertices[best], scores[best], int(evaluations > _MAX_EVALUATIONS)

        # Keep the summation order used by optim, including the cancellation
        # of the worst vertex. Roundoff here affects nearly zero fractions.
        center = -vertices[worst].copy()
        for vertex in vertices:
            center += vertex
        center /= dimensions
        reflected = 2 * center - vertices[worst]
        reflected_score = loss(reflected)
        evaluations += 1
        if reflected_score < scores[best]:
            expanded = 2 * reflected - center
            expanded_score = loss(expanded)
            evaluations += 1
            if expanded_score < reflected_score:
                vertices[worst], scores[worst] = expanded, expanded_score
            else:
                vertices[worst], scores[worst] = reflected, reflected_score
            continue

        improved = reflected_score < scores[worst]
        if improved:
            vertices[worst], scores[worst] = reflected, reflected_score
        contracted = 0.5 * vertices[worst] + 0.5 * center
        contracted_score = loss(contracted)
        evaluations += 1
        if contracted_score < scores[worst]:
            vertices[worst], scores[worst] = contracted, contracted_score
        elif not improved:
            vertices[:] = 0.5 * (vertices - vertices[best]) + vertices[best]
            size = np.abs(vertices - vertices[best]).sum()
            if size >= last_shrink_size:
                return vertices[best], scores[best], 10
            last_shrink_size = size
            refresh = True
    return vertices[best], scores[best], 1


def barrier_fit(objective, start, constraints, bounds):
    """Minimize objective(x) subject to constraints @ x >= bounds."""
    def penalized(x):
        projection = constraints @ x
        slack = projection - bounds
        if np.any(slack <= 0):
            return _INFEASIBLE
        barrier = (old_slack * np.log(slack) - projection).sum()
        return objective(x) - _MU * barrier

    current = start
    old_slack = constraints @ current - bounds
    if np.any(old_slack <= 0):
        raise ValueError("EPIC requires a strictly feasible initial point.")
    previous_loss = objective(current)
    previous_penalty = penalized(current)
    for _ in range(_MAX_OUTER):
        old_slack = constraints @ current - bounds
        candidate, penalty, status = _nelder_mead(penalized, current)
        if _converged(penalty, previous_penalty):
            return candidate, status
        loss = objective(candidate)
        if loss > previous_loss:
            return candidate, 11
        current, previous_loss, previous_penalty = candidate, loss, penalty
    return candidate, 7


def _nelder_mead_batch(loss, start):
    """Advance independent Nelder-Mead simplexes, one per row of start."""
    count, dim = start.shape
    rows = np.arange(count)
    steps = 0.1 * np.abs(start).max(axis=1)
    steps[steps == 0] = 0.1
    vertices = np.repeat(start[:, None, :], dim + 1, axis=1)
    vertices[:, 1:] += steps[:, None, None] * np.eye(dim)
    scores = np.empty((count, dim + 1))
    for j in range(dim + 1):
        scores[:, j] = loss(vertices[:, j], rows)

    tolerance = _RELTOL * (np.abs(scores[:, 0]) + _RELTOL)
    last_size = dim * steps * 10
    best = np.zeros(count, dtype=np.intp)
    evaluations = np.full(count, dim + 1)
    status = np.zeros(count, dtype=int)
    active = rows

    while active.size:
        s = scores[active]
        low, high = s.argmin(axis=1), s.argmax(axis=1)
        # A tied vertex must not displace the incumbent, even after a shrink.
        better = scores[active, low] < scores[active, best[active]]
        best[active[better]] = low[better]
        minimum = scores[active, best[active]]
        done = scores[active, high] <= minimum + tolerance[active]
        status[active[done]] = evaluations[active[done]] > _MAX_EVALUATIONS
        i, j = active[~done], high[~done]
        if not i.size:
            break

        # Use optim's exact order of additions, including the worst vertex.
        center = -vertices[i, j]
        for k in range(dim + 1):
            center += vertices[i, k]
        center /= dim
        reflected = 2 * center - vertices[i, j]
        fr = loss(reflected, i)
        expand = fr < minimum[~done]
        improved = fr < scores[i, j]
        vertices[i[improved], j[improved]] = reflected[improved]
        scores[i[improved], j[improved]] = fr[improved]

        # Both branches evaluate one more point. Contract towards the updated
        # worst vertex unless the reflection calls for expansion.
        trial = 0.5 * vertices[i, j] + 0.5 * center
        trial[expand] = 2 * reflected[expand] - center[expand]
        ft = loss(trial, i)
        accept = ft < scores[i, j]
        vertices[i[accept], j[accept]] = trial[accept]
        scores[i[accept], j[accept]] = ft[accept]
        evaluations[i] += 2

        shrink = i[~improved & ~accept]
        if shrink.size:
            pivot = vertices[shrink, best[shrink], None, :]
            vertices[shrink] = 0.5 * (vertices[shrink] - pivot) + pivot
            size = np.abs(vertices[shrink] - pivot).reshape(len(shrink), -1).sum(axis=1)
            status[shrink[size >= last_size[shrink]]] = 10
            last_size[shrink] = size

        over = (evaluations[i] > _MAX_EVALUATIONS) & (status[i] == 0)
        status[i[over]] = 1
        active = i[status[i] == 0]
        # As in optim, a refresh counts against the budget *inside* the next
        # iteration. The incumbent is selected before checking the budget again.
        if shrink.size:
            refresh = shrink[status[shrink] == 0]
            for k in range(dim + 1):
                ix = refresh[best[refresh] != k]
                if ix.size:
                    scores[ix, k] = loss(vertices[ix, k], ix)
            evaluations[refresh] += dim

    return vertices[rows, best], scores[rows, best], status


def fit_weighted_batch(profiles, mixtures, weights, starts, constraints, bounds):
    """Fit the default EPIC objective in a bounded batch of samples.

    Keep each product a matrix-vector operation. A single matrix-matrix
    multiply changes rounding near simplex boundaries, especially for NK cells.
    """
    def objective(x, rows):
        residual = (profiles @ x[..., None])[..., 0] - mixtures[rows]
        return np.nansum(weights * np.square(residual), axis=1)

    def penalized(x, rows):
        projection = (constraints @ x[..., None])[..., 0]
        slack = projection - bounds
        valid = ~np.any(slack <= 0, axis=1)
        out = np.full(len(x), _INFEASIBLE)
        ix = rows[valid]
        barrier = (old_slack[ix] * np.log(slack[valid]) - projection[valid]).sum(axis=1)
        out[valid] = objective(x[valid], ix) - _MU * barrier
        return out

    current = starts.copy()
    active = np.arange(len(current))
    old_slack = (constraints @ current[..., None])[..., 0] - bounds
    if np.any(old_slack <= 0):
        raise ValueError("EPIC requires a strictly feasible initial point.")
    last_loss = objective(current, active)
    last_penalty = penalized(current, active)
    status = np.full(len(current), 7)
    # Inner row indices are relative to the still-active outer batch.
    def loss(x, rows):
        return penalized(x, active[rows])

    for _ in range(_MAX_OUTER):
        candidate, penalty, codes = _nelder_mead_batch(loss, current[active])
        current[active] = candidate
        done = _converged(penalty, last_penalty[active])
        status[active[done]] = codes[done]
        value = objective(candidate, active)
        increased = value > last_loss[active]
        status[active[~done & increased]] = 11
        last_loss[active], last_penalty[active] = value, penalty
        active = active[~done & ~increased]
        if not active.size:
            break
        old_slack[active] = (constraints @ current[active, :, None])[..., 0] - bounds
    return current, status
