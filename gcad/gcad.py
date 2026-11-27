"""
Generic Cylindrical Algebraic Decomposition (GCAD),
as described in [S00].

S00:
    A. Strzeboński.
    "Solving Systems of Strict Polynomial Inequalities".
    J. Symb. Comput. 29, 471--480 (2000).
    https://doi.org/10.1006/jsco.1999.0327

DSS04:
    A. Dolzmann, A. Seidl, T. Sturm.
    "Efficient Projection Orders for CAD".
    ISSAC '04.
    https://doi.org/10.1145/1005285.1005303

dRE22:
    Tereso del Río, Matthew England.
    "New heuristic to choose a cylindrical algebraic
    decomposition variable ordering motivated by
    complexity analysis".
    CASC 2022.
    https://doi.org/10.1007/978-3-031-14788-3_17
    
PdRAEC23:
    Lynn Pickering, Tereso Del Rio Almajano,
    Matthew England, Kelly Cohen.
    "Explainable AI Insights for Symbolic Computation:
    A case study on selecting the variable ordering
    for cylindrical algebraic decomposition".
    J. Symb. Comput. 123, 102276 (2024)
    https://doi.org/10.1016/j.jsc.2023.102276

"""

from __future__ import annotations
import copy

from collections import defaultdict
from dataclasses import dataclass
from gcad_ext import (
    discriminant,
    factor,
    isolate_many_roots,
    resultant,
    shortest_fraction_between,
)
#from gcad.root_isolation import isolate_many_roots
import sympy as sp
from fractions import Fraction
from pielog import auto_log_trace, auto_trace, log, trace, trace_progress

@dataclass(slots=True)
class PolyRoot:
    """Real root of a polynomial."""
    poly: sp.Poly; "Polynomial defining the root."
    var_idx: int; "Index of the variable in which to find the roots."
    idx: int; "Index of the real root, if roots were ordered by value."
    value_lo: sp.Rational; "Lower bound on the root's value at the sample point."
    value_hi: sp.Rational; "Upper bound on the root's value at the sample point."
    def __repr__(self):
        p = self.poly.as_expr().subs({self.poly.gens[self.var_idx]: sp.Symbol("#")})
        p = str(p).replace(" ", "").replace("**", "^")
        return f"Root[{p}, {self.idx}]"

@dataclass(slots=True)
class AxisBound:
    """Cell boundaries along one axis."""
    var: sp.Symbol; "Variable name corresponding to this axis."
    point: sp.Rational; "A sample var value inside the cell."
    cell_lo: PolyRoot | None; "Lower bounding value. `None` means negative infinity."
    cell_hi: PolyRoot | None; "Higher bounding value. `None` means positive infinity."
    def __repr__(self):
        lo = "-∞" if self.cell_lo is None else str(self.cell_lo)
        hi = "∞" if self.cell_hi is None else str(self.cell_hi)
        return f"{lo} < {self.var} < {hi}"

Cell = list[AxisBound]

def uniq(seq: list) -> list:
    """Remove duplicates, preserve order."""
    seen = set()
    result = []
    for item in seq:
        if item not in seen:
            seen.add(item)
            result.append(item)
    return result

def SFRP(polys: list[sp.Poly], variables: list[sp.Symbol]) -> list[sp.Poly]:
    """
    Square-free and relatively prime polynomials multiplicatively
    generating the product of polys. (Definition 3.2 of [S00])
    """
    assert isinstance(polys, list)
    for p in polys:
        assert isinstance(p, sp.Poly)
        assert p.gens == tuple(variables)
    n = len(polys)
    result = []
    ff = []
    for k, p in enumerate(polys):
        with trace(f"{k+1}/{n} factor({p.length()}t {p.total_degree()}d)"):
            ff.append(factor(p))
    for content, factors in ff:
        for poly, exp in factors:
            assert isinstance(poly, sp.Poly)
            assert p.domain == sp.ZZ
            assert poly.gens == tuple(variables)
            assert poly.LC().is_positive
            result.append(poly)
    return uniq(result)

def PR(polys: list[sp.Poly], var: sp.Symbol, rest: list[sp.Symbol]) -> list[sp.Poly]:
    """
    The set of leading coefficients, discriminants, and pairwise
    resultants of the given list of square-free co-prime polynomials,
    with respect to the given variable (Definition 3.2 of [S00]).
    """
    result = []
    n = len(polys)
    for k, p in enumerate(polys):
        if len(rest) > 0:
            lc = sp.Poly(sp.LC(p, var), *rest)
            assert lc != 0
            assert isinstance(lc, sp.Poly)
            result.append(lc)
        with trace(f"{k+1}/{n} discriminant({p.length()}t {p.total_degree()}d)"):
            disc = discriminant(p, p.gens.index(var))
            disc = sp.Poly(disc, *rest)
        if disc != 0:
            assert isinstance(disc, sp.Poly)
            result.append(disc)
    for i in range(n):
        pi = polys[i]
        for j in range(i + 1, n):
            pj = polys[j]
            with trace(f"{n*i+j+1-((i+1)*(i+2)//2)}/{n*(n-1)//2} resultant({pi.length()}t {pi.total_degree()}d, {pj.length()}t {pj.total_degree()}d)"):
                r = resultant(pi, pj, pi.gens.index(var))
                r = sp.Poly(r, *rest)
            if r != 0:
                assert isinstance(r, sp.Poly)
                result.append(r)
    return uniq(result)

def SFRP_PR(
    polys: list[sp.Poly], var: sp.Symbol, varlist: list[sp.Symbol]
) -> list[sp.Poly]:
    """Same as SFRP(PR(polys, var, varlist), varlist)."""
    return SFRP(PR(polys, var, varlist), varlist)

@auto_log_trace
def GPROJ(positives: list[sp.Poly], varlist: list[sp.Symbol]) -> list[list[sp.Poly]]:
    """
    Generic projection (Algorithm 3.4 of [S00]). Return the list
    of $pr_i$, as polynomials with integer coefficients.
    """
    n = len(varlist)
    pr: list[list[sp.Poly]] = [[] for k in range(n)]
    with trace(f"{varlist[n-1]}"):
        pr[n - 1] = SFRP([sp.Poly(p, *varlist) for p in positives], varlist)
    for k in reversed(range(0, n - 1)):
        with trace(f"{varlist[k]}"):
            pr[k] = SFRP_PR(pr[k + 1], varlist[k + 1], varlist)
    # Filter out constants polys from the projection: these never
    # have roots, so we can safely skip them.
    pr = [
        [sp.Poly(p, *varlist[: k + 1]) for p in polys if p.degree(varlist[k]) >= 1]
        for k, polys in enumerate(pr)
    ]
    return pr

@auto_log_trace
def greedy_sotd_order(
    relations: sp.Expr | list[sp.Expr], var_groups: list[list[sp.Symbol]]
) -> list[sp.Symbol]:
    """
    Variable order that greedily minimizes the "sum of total
    degrees" metric, as advocated in [DSS04].
    """
    rev_order = []
    vg = copy.deepcopy(var_groups)
    varlist = [v for g in vg for v in g]
    positives = relations_to_positives(relations, varlist)
    trace_progress(0, len(varlist))
    pr = SFRP([sp.Poly(p, *varlist) for p in positives], varlist)
    for group in reversed(vg):
        group = list(group)
        log(f"Searching among {group}")
        while len(group) > 1:
            n = len(varlist) - len(rev_order)
            with trace(f"Var #{n}"):
                best_sotd = None
                for var in group:
                    with trace(f"Trying {var}"):
                        new_pr = SFRP_PR(pr, var, varlist)
                    new_sotd = sum(sum(m) for p in new_pr for m in p.monoms())
                    if best_sotd is None or new_sotd <= best_sotd:
                        best_var = var
                        best_pr = new_pr
                        best_sotd = new_sotd
                log(f"Best var #{n}: {best_var}")
                rev_order.append(best_var)
                group.remove(best_var)
                pr = best_pr
            trace_progress(len(rev_order), len(varlist))
        if len(group) == 1:
            n = len(varlist) - len(rev_order)
            with trace(f"Var #{n}"):
                var = group[0]
                log(f"Best var #{n}: {var} (the only remaining)")
                if n > 1:
                    with trace(f"{var}"):
                        pr = SFRP_PR(pr, var, varlist)
                rev_order.append(var)
            trace_progress(len(rev_order), len(varlist))
    return list(reversed(rev_order))

@auto_log_trace
def greedy_mods_order(
    relations: sp.Expr | list[sp.Expr], var_groups: list[list[sp.Symbol]]
) -> list[sp.Symbol]:
    """
    Variable order that greedily minimizes the "multiplication
    of degree sum" metric, as advocated in [dRE22].
    """
    rev_order = []
    vg = copy.deepcopy(var_groups)
    varlist = [v for g in vg for v in g]
    positives = relations_to_positives(relations, varlist)
    trace_progress(0, len(varlist))
    pr = SFRP([sp.Poly(p, *varlist) for p in positives], varlist)
    for group in reversed(vg):
        log(f"Searching among {group}")
        while len(group) > 1:
            n = len(varlist) - len(rev_order)
            with trace(f"Var #{n}"):
                best_mods = None
                for var in group:
                    log(f'{var} {[p.degree(var) for p in pr]} {sum(p.degree(var) for p in pr)}')
                    new_mods = sum(p.degree(var) for p in pr)
                    if best_mods is None or new_mods < best_mods:
                        best_var = var
                        best_mods = new_mods
                        # Ideas: If new_mods == best_mods 
                        # - check individual max degree of polys?
                        # - check number of polys with max degree?
                        # - take a set of possibly best and look at next projection?
                log(f"Best var #{len(varlist) - len(rev_order)}: {best_var}")
                rev_order.append(best_var)
                group.remove(best_var)
                if n > 2: 
                    pr = SFRP_PR(pr, best_var, varlist)
            trace_progress(len(rev_order), len(varlist))
        if len(group) == 1:
            n = len(varlist) - len(rev_order)
            best_var = group[0]
            log(f"Best var #{n}: {best_var} (the only remaining)")
            rev_order.append(best_var)
            if n > 1:
                # Project out variable so it does not appear
                # when considering next group
                pr = SFRP_PR(pr, best_var, varlist)
            trace_progress(len(rev_order), len(varlist))
    return list(reversed(rev_order))

@auto_log_trace
def greedy_t1_order(
    relations: sp.Expr | list[sp.Expr], var_groups: list[list[sp.Symbol]]
) -> list[sp.Symbol]:
    """
    Variable order that greedily minimizes the "t1" metric,
    as advocated in [PdRAEC23].
    """
    rev_order = []
    vg = copy.deepcopy(var_groups)
    varlist = [v for g in vg for v in g]
    positives = relations_to_positives(relations, varlist)
    trace_progress(0, len(varlist))
    pr = SFRP([sp.Poly(p, *varlist) for p in positives], varlist)
    for group in reversed(vg):
        log(f"Searching among {group}")
        while len(group) > 1:
            n = len(varlist) - len(rev_order)
            with trace(f"Var #{n}"):
                best_sum_max_vi = None
                best_avg_avg_vi = None
                best_sum_sum_vi = None
                for var in group:
                    vpos = varlist.index(var)
                    sum_max_vi = 0
                    sum_sum_vi = 0
                    sum_avg_vi = 0
                    for p in pr:
                        v = [m[vpos] for m in p.monoms()]
                        sum_max_vi += max(v)
                        sum_sum_vi += sum(v)
                        sum_avg_vi += Fraction(sum(v), len(v))
                    avg_avg_vi = Fraction(sum_avg_vi, len(pr))
                    log(f'{var} {sum_max_vi} {avg_avg_vi} ({float(avg_avg_vi):1.4e}) {sum_sum_vi}')
                    if best_sum_max_vi is None or (sum_max_vi, avg_avg_vi, sum_sum_vi) < (best_sum_max_vi, best_avg_avg_vi, best_sum_sum_vi):
                        best_var = var
                        best_sum_max_vi = sum_max_vi
                        best_avg_avg_vi = avg_avg_vi
                        best_sum_sum_vi = sum_sum_vi
                log(f"Best var #{len(varlist) - len(rev_order)}: {best_var}")
                rev_order.append(best_var)
                group.remove(best_var)
                if n > 2:
                    pr = SFRP_PR(pr, best_var, varlist)
            trace_progress(len(rev_order), len(varlist))
        if len(group) == 1:
            n = len(varlist) - len(rev_order)
            best_var = group[0]
            log(f"Best var #{n}: {best_var} (the only remaining)")
            rev_order.append(best_var)
            if n > 1:
                # Project out variable so it does not appear
                # when considering next group
                pr = SFRP_PR(pr, best_var, varlist)
            trace_progress(len(rev_order), len(varlist))
    return list(reversed(rev_order))

def isolate_real_roots(pr: list[sp.Poly], subs: dict, var: sp.Symbol) -> list[PolyRoot]:
    """
    Find all real roots of the given list of square-free
    co-prime polynomials (Algorithm 3.5, step 3).
    """
    intervals = isolate_many_roots(
        [p.subs(subs).clear_denoms(convert=True)[1] for p in pr]
    )
    roots = [
        PolyRoot(p, p.gens.index(var), ridx, lo, hi)
        for p, i in zip(pr, intervals)
        for ridx, (lo, hi) in enumerate(i)
    ]
    roots.sort(key=lambda r: r.value_lo)
    return roots

@auto_log_trace
def RSFC(
    positives: list[sp.Poly],
    pr: list[list[sp.Poly]],
    varlist: list[sp.Symbol],
    max_cells: int | None = None,
) -> list[Cell]:
    """Recursive Solution Formula Construction (Algorithm 3.5 of [S00])."""
    def _RSFC(cell: Cell, positives: list[sp.Poly]):
        nonlocal n_rejected_cells, n_early_exits
        k = len(cell)
        if k >= len(varlist):
            if all(sp.sign(p.as_expr()) > 0 for p in positives):
                all_cells.append(cell)
            else:
                n_rejected_cells += 1
        else:
            # Early exit check.
            for p in positives:
                if p.total_degree() <= 0:
                    if sp.sign(p.as_expr()) < 0:
                        n_early_exits[k] += 1
                        return
            var = varlist[k]
            subs = dict(zip(varlist, (ab.point for ab in cell)))
            roots = isolate_real_roots(pr[k], subs, var)
            # Get a sample coordinate strictly inside each region
            # (i.e. between the roots), and recurse to the next var.
            if len(roots) > 0:
                hi = roots[0]
                mid = int(hi.value_lo) - 1
                _RSFC(
                    cell + [AxisBound(var, mid, None, hi)],
                    [p.subs({var: mid}) for p in positives],
                )
                if max_cells and len(all_cells) > max_cells: return
                for i in range(len(roots) - 1):
                    lo = roots[i]
                    hi = roots[i + 1]
                    a = lo.value_hi
                    b = hi.value_lo
                    mid = shortest_fraction_between(
                        a if lo.value_lo != lo.value_hi else a + (b - a) / 1024,
                        b if hi.value_lo != hi.value_hi else b - (b - a) / 1024,
                    )
                    _RSFC(
                        cell + [AxisBound(var, mid, lo, hi)],
                        [p.subs({var: mid}) for p in positives],
                    )
                    if max_cells and len(all_cells) > max_cells: return
                lo = roots[-1]
                mid = int(lo.value_hi) + 1
                _RSFC(
                    cell + [AxisBound(var, mid, lo, None)],
                    [p.subs({var: mid}) for p in positives],
                )
            else:
                mid = sp.Rational(0)
                _RSFC(
                    cell + [AxisBound(var, mid, None, None)],
                    [p.subs({var: mid}) for p in positives],
                )
    positives = [sp.Poly(p, *varlist) for p in positives]
    all_cells = []
    n_rejected_cells = 0
    n_early_exits = [0] * len(varlist)
    _RSFC([], positives)
    log(f"Cells: {len(all_cells)} accepted, {n_rejected_cells} rejected")
    log(f"Early exits: {n_early_exits}")
    return all_cells

@auto_trace
def relations_to_positives(
    relations: sp.Expr | list[sp.Expr], varlist: list[sp.Symbol]
) -> list[sp.Poly]:
    """
    Turn one or more $a>b$ or $a<b$ relations into a list of positive
    expressions (i.e. turn $a>b$ into $a-b$, and $a<b$ into $b-a$).
    """
    positives = []
    todo = [relations]
    while todo:
        ex = todo.pop()
        if isinstance(ex, sp.StrictGreaterThan):
            positives.append(ex.lhs - ex.rhs)
        elif isinstance(ex, sp.StrictLessThan):
            positives.append(ex.rhs - ex.lhs)
        elif isinstance(ex, list):
            todo.extend(ex)
        elif isinstance(ex, sp.And):
            todo.extend(ex.args)
        elif ex == True:
            pass
        else:
            raise ValueError(f"Not a supported relation: {ex}")
    # We want to consistently have the positives to be multivariate
    # polynomials in all the variables with integer coefficients.
    return [sp.Poly(p, *varlist).clear_denoms(convert=True)[1] for p in positives]

@auto_log_trace
def GCAD(relations: sp.Expr | list[sp.Expr], varlist: list[sp.Symbol]) -> list[Cell]:
    """
    Generic Cylindrical Algebraic Decomposition (Algorithm 3.1 of
    [S00]). Take one or multiple multivariate polynomial
    inequalities, and decompose the region their conjunction
    defines into a set of cells. (The list of boundaries from
    the original algorithm is not computed here).
    """
    positives = relations_to_positives(relations, varlist)
    pr = GPROJ(positives, varlist)
    cells = RSFC(positives, pr, varlist)
    # At this point users of the API should consider merging
    # cells. We don't do that here.
    return cells

@auto_log_trace
def find_instance(
    relations: sp.Expr | list[sp.Expr], varlist: list[sp.Symbol]
) -> list[sp.Rational] | None:
    """
    Find a rational point that lies inside a region defined by
    the conjunction of the given polynomial relations (using
    GCAD), and return its coordinates, or None, if no such point
    exists.
    """
    positives = relations_to_positives(relations, varlist)
    pr = GPROJ(positives, varlist)
    cells = RSFC(positives, pr, varlist, 1)
    if len(cells) > 0:
        return [ab.point for ab in cells[0]]
    else:
        return None

@auto_log_trace
def merge(cells: list[Cell]) -> list[Cell]:
    """
    Merge adjacent cells (Remark 3.7 of [S00]) using an aggressive
    merging strategy, merging cells even if the inequalities may
    not hold at the boundaries between the cells.
    """
    if len(cells) == 0:
        return []
    def PolyRoot_eq(r1: PolyRoot | None, r2: PolyRoot | None) -> bool:
        if r1 is None: return False # Infinity is never a separator
        if r2 is None: return False # Infinity is never a separator
        return r1.idx == r2.idx and r1.poly == r2.poly
    def AxisBound_eq(ab1: AxisBound, ab2: AxisBound) -> bool:
        return (ab1.cell_lo is ab2.cell_lo or PolyRoot_eq(ab1.cell_lo, ab2.cell_lo)) and \
               (ab1.cell_hi is ab2.cell_hi or PolyRoot_eq(ab1.cell_hi, ab2.cell_hi))
    def Cell_eq(c1: Cell, c2: Cell) -> bool:
        return all(AxisBound_eq(ab1, ab2) for ab1, ab2 in zip(c1, c2))
    def Cell_axis_key(c: Cell, k: int) -> tuple:
        return tuple(
            (
                id(ab.cell_lo.poly) if ab.cell_lo is not None else None,
                ab.cell_lo.idx if ab.cell_lo is not None else None,
                id(ab.cell_hi.poly) if ab.cell_hi is not None else None,
                ab.cell_hi.idx if ab.cell_hi is not None else None,
            )
            for i, ab in enumerate(c)
            if i != k
        )
    dim = len(cells[0])
    face_lo2cells = defaultdict(list)
    face_hi2cells = defaultdict(list)
    remaining_cells = set()
    todo = list(cells)
    cells = []
    ntodo0 = len(todo)
    while todo:
        trace_progress(ntodo0 - len(todo), ntodo0)
        c = todo.pop()
        merged = None
        for k in range(dim):
            kkey = Cell_axis_key(c, k)
            # Try to find cells to merge with along dimension k from below.
            if c[k].cell_lo is not None:
                face_lo = (k, id(c[k].cell_lo.poly), c[k].cell_lo.idx, kkey)
                candidates = face_hi2cells.get(face_lo)
                if candidates is not None:
                    for idx in candidates:
                        c0 = cells[idx]
                        assert PolyRoot_eq(c0[k].cell_hi, c[k].cell_lo)
                        assert Cell_eq(c0[:k], c[:k])
                        assert Cell_eq(c0[k+1:], c[k+1:])
                        c = list(c)
                        c[k] = AxisBound(c[k].var, c[k].point, c0[k].cell_lo, c[k].cell_hi)
                        merged = (c, idx)
                        break
            # Try to find cells to merge with along dimension k from above.
            if merged is None and c[k].cell_hi is not None:
                face_hi = (k, id(c[k].cell_hi.poly), c[k].cell_hi.idx, kkey)
                candidates = face_lo2cells.get(face_hi)
                if candidates is not None:
                    for idx in candidates:
                        c2 = cells[idx]
                        assert PolyRoot_eq(c[k].cell_hi, c2[k].cell_lo)
                        assert Cell_eq(c[:k], c2[:k])
                        assert Cell_eq(c[k+1:], c2[k+1:])
                        c = list(c)
                        c[k] = AxisBound(c[k].var, c[k].point, c[k].cell_lo, c2[k].cell_hi)
                        merged = (c, idx)
                        break
            if merged is not None:
                break
        if merged is not None:
            # Enqueue the combined cell, and remove the one that
            # was merged from the tables.
            c, idx = merged
            todo.append(c)
            cx = cells[idx]
            for k in range(dim):
                kkey = Cell_axis_key(cx, k)
                if cx[k].cell_lo is not None:
                    face_lo = (k, id(cx[k].cell_lo.poly), cx[k].cell_lo.idx, kkey)
                    face_lo2cells[face_lo].remove(idx)
                if cx[k].cell_hi is not None:
                    face_hi = (k, id(cx[k].cell_hi.poly), cx[k].cell_hi.idx)
                    face_hi2cells[face_hi].append(idx)
            remaining_cells.remove(idx)
        else:
            # No merge. Add the new cell to the tables.
            idx = len(cells)
            cells.append(c)
            for k in range(dim):
                kkey = Cell_axis_key(c, k)
                if c[k].cell_lo is not None:
                    face_lo = (k, id(c[k].cell_lo.poly), c[k].cell_lo.idx, kkey)
                    face_lo2cells[face_lo].append(idx)
                if c[k].cell_hi is not None:
                    face_hi = (k, id(c[k].cell_hi.poly), c[k].cell_hi.idx, kkey)
                    face_hi2cells[face_hi].append(idx)
            remaining_cells.add(idx)
    # Return the remaining cells, skipping merged ones.
    return [cells[idx] for idx in sorted(remaining_cells)]

from gcad_ext import PR, SFRP, SFRP_PR, RSFC
