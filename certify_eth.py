"""Offline algebraic and finite-volume checks for PC-000664."""

import json
from itertools import product
from math import isqrt
from pathlib import Path
import os

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import sympy as sp
from scipy.linalg import eigh


from scipy.integrate import quad
from scipy.sparse import csr_matrix, eye, kron


def exact_checks():
    identity = sp.eye(2)
    flip = sp.Matrix([[0, 1], [1, 0]])
    phase = sp.diag(1, -1)
    imaginary = sp.I * flip * phase
    tensor = sp.kronecker_product
    bond = (tensor(flip, flip) + tensor(imaginary, imaginary)
            + 2 * tensor(phase, phase) + tensor(flip, phase) + tensor(phase, flip)
            - tensor(flip + phase, identity) - tensor(identity, flip + phase))
    assert bond.trace() == 0 and bond[:, 0] == sp.zeros(4, 1)
    assert bond == sp.Matrix([[0, 0, 0, 0], [0, -2, 2, -2],
                              [0, 2, -2, -2], [0, -2, -2, 4]])
    pauli = [flip, imaginary, phase, identity]
    coefficients = sp.Matrix([[(bond * tensor(left, right)).trace()/4
                               for right in pauli] for left in pauli])
    assert coefficients == sp.Matrix([[1, 0, 1, -1], [0, 1, 0, 0],
                                      [1, 0, 2, -1], [-1, 0, -1, 0]])
    coupling = coefficients[:3, :3]
    assert coupling.det() == 1 and coupling.eigenvals() == {
        1: 1, (3 + sp.sqrt(5))/2: 1, (3 - sp.sqrt(5))/2: 1}
    comm = tensor(bond, identity) * tensor(identity, bond)
    comm -= tensor(identity, bond) * tensor(bond, identity)
    assert (comm.H * comm).trace() == 704
    angle = sp.symbols('angle', real=True)
    profile = sp.sqrt(2) * sp.cos(sp.pi * angle)
    for function, target in ((profile, 1), (profile.diff(angle), sp.pi**2)):
        assert sp.integrate(function**2, (angle, -sp.S.Half, sp.S.Half)) == target
    shift = sp.symbols('shift', real=True)
    overlap = sp.integrate(profile * profile.subs(angle, angle-shift),
                           (angle, shift-sp.S.Half, sp.S.Half))
    expected = (1-shift)*sp.cos(sp.pi*shift) + sp.sin(sp.pi*shift)/sp.pi
    assert sp.simplify(overlap - expected) == 0
    return np.asarray(bond, dtype=int)


def embed(bond, length, site):
    dimension = 1 << length
    columns = np.arange(dimension)
    first, second = 1 << site, 1 << ((site + 1) % length)
    local = 2 * ((columns & first) != 0) + ((columns & second) != 0)
    result = np.zeros((dimension, dimension), dtype=int)
    for output in range(4):
        rows = (columns & ~(first | second)) | (output // 2 * first + output % 2 * second)
        result[rows, columns] = bond[output, local]
    return result


def filter_checks():
    def profile(point):
        return np.sqrt(2) * np.cos(np.pi * point) if abs(point) <= 0.5 else 0.0

    def density(freq):
        scaled = freq / (2 * np.pi)
        return (np.sinc(scaled - 0.5) + np.sinc(scaled + 0.5))**2 / (4 * np.pi)

    cutoff = 2048 * np.pi
    nodes, weights = np.polynomial.legendre.leggauss(20)
    frequencies = (np.arange(2048)[:, None] + (nodes + 1)/2) * np.pi
    measure = np.pi * weights * density(frequencies)

    def cosine_integral(gap):
        return np.sum(measure * np.cos(gap * frequencies))

    errors = []
    for gap in (0.05, 0.25, 0.61, 0.99, 1, 1.2, 2):
        overlap = quad(lambda point: profile(point) * profile(point - gap),
                       -0.5, 0.5, points=[min(0.5, gap - 0.5)])[0]
        clipped = min(gap, 1)
        exact = (1-clipped)*np.cos(np.pi*clipped) + np.sin(np.pi*clipped)/np.pi
        assert abs(exact-overlap) < 1e-14
        errors.append(abs(overlap - cosine_integral(gap)))
    mass, second = measure.sum(), np.sum(measure * frequencies**2)
    assert max(errors) < 1e-11 and 0 < 1 - mass < 3e-9
    assert 0 < np.pi**2 - second < 8 * np.pi / cutoff / (1 - (np.pi / cutoff)**2)**2
    print(f'filter: max error={max(errors):.2e}, truncated mass={mass:.11f}, second={second:.9f}')
    return dict(max_error=float(f'{max(errors):.3g}'), mass=round(float(mass), 11),
                truncated_second=round(float(second), 9), exact_second='pi^2', norm_squared=1)


def rational_pair(levels, generator):
    size = len(levels)
    energies = [sp.Rational(str(value)) for value in levels]
    hamiltonian = sp.diag(*energies)
    values = generator.integers(-20, 21, size=size).tolist()
    rotation = sp.eye(size)
    for energy in sorted(set(energies)):
        direction = sp.Matrix([int(generator.integers(1, 10)) if value == energy else 0
                               for value in energies])
        rotation -= 2*direction*direction.T/direction.dot(direction)
    assert rotation.T*rotation == sp.eye(size)
    pinched = rotation*sp.diag(*values)*rotation.T
    raw = sp.Matrix(generator.integers(-9, 10, size=(size, size)).tolist())
    test = pinched + sp.Matrix(size, size, lambda row, col:
        sp.I*(raw[row, col]-raw[col, row]) if energies[row] != energies[col] else 0)
    primitive = sp.Matrix(size, size, lambda row, col:
        test[row, col]/(sp.I*(energies[row]-energies[col])) if energies[row] != energies[col] else 0)
    assert test == test.H and primitive == primitive.H
    residual = test-sp.I*(hamiltonian*primitive-primitive*hamiltonian)
    assert rotation.T*residual*rotation == sp.diag(*values)
    index = max(range(size), key=lambda position: abs(values[position]))
    witness = rotation[:, index]
    assert hamiltonian*witness == energies[index]*witness
    assert abs((witness.H*test*witness)[0]) == max(map(abs, values))


def duality():
    rng = np.random.default_rng(664)
    rational_rng = np.random.default_rng(664)
    errors = []
    for levels in ([0]*5, [-3, -3, 0, 0, 0, 1, 4, 4], [0, 0, 0.001, 0.001, 2]):
        size = len(levels)
        gaps = np.subtract.outer(levels, levels)

        def draw():
            return rng.normal(size=(size, size)) + 1j * rng.normal(size=(size, size))

        for _ in range(20):
            rational_pair(levels, rational_rng)
            basis = np.linalg.qr(draw())[0]
            hamiltonian = (basis * levels) @ basis.conj().T
            raw = draw()
            test = raw + raw.conj().T
            rotated = basis.conj().T @ test @ basis
            diagonal = rotated * (gaps == 0)
            values, vectors = np.linalg.eigh(diagonal)
            index = abs(values).argmax()
            witness = basis @ vectors[:, index]
            assert np.linalg.norm(hamiltonian @ witness - np.vdot(witness, hamiltonian @ witness)*witness) < 1e-10
            lower = abs(np.vdot(witness, test @ witness))
            inverse = np.divide(rotated, 1j*gaps, where=gaps != 0, out=np.zeros_like(rotated))
            primitive = basis @ inverse @ basis.conj().T
            assert np.allclose(primitive, primitive.conj().T)
            residual = test - 1j*(hamiltonian @ primitive - primitive @ hamiltonian)
            errors.append(abs(np.linalg.norm(residual, 2) - lower))
            assert np.linalg.norm(residual - basis @ diagonal @ basis.conj().T, 2) < 1e-11
    assert len(errors) == 60 and max(errors) < 1e-12
    print(f'duality: {len(errors)} primal/dual pairs, max gap={max(errors):.2e}')
    return dict(numerical_pairs=len(errors), exact_pairs=60, exact_gap=0, seed=664, gap_below=1e-12)


def orbits(shift, reflection=None):
    unseen = set(range(len(shift)))
    columns = []
    while unseen:
        seed = min(unseen)
        orbit = {seed}
        point = shift[seed]
        while point != seed:
            orbit.add(point)
            point = shift[point]
        if reflection is not None:
            orbit.update(reflection[list(orbit)])
        unseen.difference_update(orbit)
        column = np.zeros(len(shift))
        column[list(orbit)] = 1 / np.sqrt(len(orbit))
        columns.append(column)
    return np.column_stack(columns)


def polynomial(matrix):
    domain = sp.Matrix(matrix.tolist()).to_DM().to_dense()
    return [int(value) for value in domain.rep.charpoly()]


def spectrum(total, shift, reflect, length):
    generators = [reflect]
    if length % 2 == 0:
        half = np.arange(len(shift))
        for _ in range(length//2):
            half = shift[half]
        generators.append(half)
    factors = []
    for signs in product((1, -1), repeat=len(generators)):
        unseen = set(range(len(shift)))
        representatives, rows, columns, data = [], [], [], []
        while unseen:
            seed = min(unseen)
            orbit = {seed: 1}
            compatible = True
            for perm, sign in zip(generators, signs):
                for point, weight in list(orbit.items()):
                    image = perm[point]
                    if orbit.setdefault(image, sign*weight) != sign*weight:
                        compatible = False
            unseen.difference_update(orbit)
            if compatible:
                rows.extend(orbit)
                columns.extend([len(representatives)]*len(orbit))
                data.extend(orbit.values())
                representatives.append(seed)
        if not representatives:
            continue
        basis = csr_matrix((data, (rows, columns)), shape=(len(shift), len(representatives)))
        action = total @ basis
        block = action[representatives]
        assert (action - basis @ block).nnz == 0
        factors.append(polynomial(block.toarray()))
    assert sum(len(factor)-1 for factor in factors) == len(shift)
    return factors


def shell_count(coefficients, length):
    scale = 10**6
    edge = isqrt(isqrt(length**3 * scale**4))
    variable = sp.Symbol('energy')
    scaled = sp.Poly.from_list([value * scale**index for index, value in enumerate(coefficients)], variable)

    def variations(poly):
        signs = [value > 0 for value in poly.all_coeffs() if value]
        return sum(left != right for left, right in zip(signs, signs[1:]))

    def outside(radius):
        return variations(scaled.shift(radius)) + variations(scaled.transform(
            sp.Poly(-variable-radius, variable), sp.Poly(1, variable)))

    assert outside(edge) == outside(edge+1)
    return scaled.degree() - outside(edge)


def check_ring(bond, length):
    dimension = 1 << length
    terms = [embed(bond, length, site) for site in range(length)]
    total = sum(terms)
    assert not total[:, 0].any() and np.sum(total**2) == 16 * length * dimension
    indices = np.arange(dimension)
    shift = (indices * 2) % dimension + (indices >> (length - 1))
    words = [format(number, f'0{length}b') for number in indices]
    assert np.array_equal(shift, [int(word[1:] + word[0], 2) for word in words])
    reflect = np.array([int(word[::-1], 2) for word in words])
    assert shift[0] == reflect[0] == 0
    term = kron(csr_matrix(bond), eye(dimension//4, dtype=int), format='csr')
    independent = csr_matrix(total.shape, dtype=int)
    for _ in range(length):
        independent += term
        term = term[shift][:, shift]
    assert np.array_equal(total, independent.toarray())
    assert (independent[reflect][:, reflect] - independent).nnz == 0
    factors = spectrum(independent, shift, reflect, length)
    assert np.array_equal(total[np.ix_(shift, shift)], total)
    magnetization = np.array([length - 2 * index.bit_count() for index in indices])
    assert np.sum(magnetization**2) == dimension * length
    weights = np.cos(2 * np.pi * np.arange(length) / length)
    slow = sum(weight * term for weight, term in zip(weights, terms)) / length
    blocks = [(term + terms[(site + 1) % length]) / 2 for site, term in enumerate(terms)]
    averaged = sum(block @ block for block in blocks) / length
    assert np.linalg.eigvalsh(averaged - np.cos(np.pi / length)**2 * slow @ slow)[0] > -1e-10
    energies, vectors = eigh(total)
    inverse = vectors.T
    basis_slow = inverse @ slow @ vectors
    width = 6 / length
    gaps = np.abs(energies[:, None] - energies[None, :])
    ratio = np.minimum(gaps / width, 1)
    overlap = (1 - ratio) * np.cos(np.pi * ratio) + np.sin(np.pi * ratio) / np.pi
    assert np.all(2 * (1 - overlap) <= (np.pi * gaps / width)**2 + 1e-11)
    dephased = basis_slow * overlap
    error = np.linalg.norm(basis_slow - dephased, 2)
    bound = np.pi * np.linalg.norm((energies[:, None] - energies) * basis_slow, 2) / width
    assert error <= bound + 1e-10
    projected = np.eye(dimension, dtype=int)
    translates = np.zeros_like(projected)
    for _ in range(length):
        translates += projected
        projected = projected[shift]
    assert np.array_equal(translates @ translates, length * translates)
    assert np.array_equal(translates @ total, total @ translates)
    assert translates.diagonal() @ magnetization == 0
    sector = inverse @ translates @ vectors / length
    shell = np.abs(energies) <= length**0.75
    density = vectors[:, shell] @ sector[np.ix_(shell, shell)] @ vectors[:, shell].T
    rank = round(np.trace(density))
    assert abs(np.trace(density) - rank) < 1e-8 and abs(density[0, 0] - 1) < 1e-9
    mean = density.diagonal() @ magnetization / (length * rank)
    assert abs(mean) <= 1 + 1e-12 and np.linalg.norm(density @ density - density) < 1e-8
    record = dict(length=length, scar_energy=0, second_moment=16*length,
                  characteristic_factors=factors, filter_error=round(float(error), 8),
                  filter_bound=round(float(bound), 8))
    for label, symmetry in [('zero', None), ('even_zero', reflect)]:
        basis = orbits(shift, symmetry)
        indicators = (basis != 0).astype(int)
        action = independent @ indicators
        integer_block = action[indicators.argmax(axis=0)]
        assert np.array_equal(action, indicators @ integer_block)
        exact_rank = shell_count(polynomial(integer_block), length)
        block = basis.T @ (independent @ basis)
        assert np.allclose(independent @ basis, basis @ block)
        levels, modes = np.linalg.eigh(block)
        inside = abs(levels) <= length**0.75
        assert inside.sum() == exact_rank
        states = basis @ modes[:, inside]
        sector_density = states @ states.T
        target = density if symmetry is None else (density + density[reflect])/2
        assert np.linalg.norm(sector_density-target) < 1e-8
        assert abs(sector_density[0, 0]-1) < 1e-9
        local = (np.sum(states[:dimension//2]**2)-np.sum(states[dimension//2:]**2))/exact_rank
        if symmetry is None:
            assert rank == exact_rank and abs(local-mean) < 1e-9
        record[label] = dict(rank=exact_rank, dimension=len(block),
                             mean=round(float(local), 10), discrepancy=round(float(1-local), 10))
    assert not block[:, 0].any()
    spacings = np.diff(np.linalg.eigvalsh(block[1:, 1:]))
    assert np.all(spacings > 1e-9)
    ratios = np.minimum(spacings[:-1], spacings[1:])/np.maximum(spacings[:-1], spacings[1:])
    record['spacing'] = dict(count=len(ratios), mean=round(float(ratios.mean()), 8))
    print(f"L={length}: ranks {rank}/{exact_rank}, even discrepancy {1-local:.8f}")
    return record


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    local_bond = exact_checks()
    result = dict(bond=local_bond.tolist(), commutator_squared=704,
                  coupling=['1', '(3-sqrt(5))/2', '(3+sqrt(5))/2'],
                  filter=filter_checks(), duality=duality(),
                  rings=[check_ring(local_bond, size) for size in range(3, 11)])
    destination = Path(__file__).resolve().parent / 'results' / 'certificate.json'
    destination.parent.mkdir(exist_ok=True)
    destination.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    print('ALL CHECKS PASSED')
