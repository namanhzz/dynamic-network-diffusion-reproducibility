// Exact finite-support evaluation of the one-dimensional diffusivity at p=1/2.
// Run with Node.js. Every arithmetic operation before decimal display is rational.
function gcd(a, b) {
  a = a < 0n ? -a : a;
  while (b !== 0n) {
    [a, b] = [b, a % b];
  }
  return a;
}

class Rational {
  constructor(numerator, denominator = 1n) {
    if (denominator < 0n) {
      numerator = -numerator;
      denominator = -denominator;
    }
    const common = gcd(numerator, denominator);
    this.numerator = numerator / common;
    this.denominator = denominator / common;
  }

  add(other) {
    return new Rational(
      this.numerator * other.denominator + this.denominator * other.numerator,
      this.denominator * other.denominator
    );
  }

  negate() {
    return new Rational(-this.numerator, this.denominator);
  }

  subtract(other) {
    return this.add(other.negate());
  }

  multiply(other) {
    return new Rational(this.numerator * other.numerator, this.denominator * other.denominator);
  }

  divide(other) {
    return new Rational(this.numerator * other.denominator, this.denominator * other.numerator);
  }

  below(other) {
    return this.numerator * other.denominator < this.denominator * other.numerator;
  }

  decimal(outward) {
    const scale = 10n ** 12n;
    const scaledNumerator = this.numerator * scale + (outward ? this.denominator - 1n : 0n);
    const scaled = scaledNumerator / this.denominator;
    const fractionalDigits = (scaled % scale).toString().padStart(12, '0');
    return (scaled / scale).toString() + '.' + fractionalDigits;
  }
}

const zero = new Rational(0n);
const one = new Rational(1n);
const two = new Rational(2n);
const quarter = new Rational(1n, 4n);
const half = new Rational(1n, 2n);

// Each bond has index i when it joins i and i+1. A Walsh monomial is
// serialized by its finite, ordered set of bond indices.
const drift = new Map([['0', quarter], ['-1', quarter.negate()]]);

function support(key) {
  return key === '' ? [] : key.split(',').map(Number);
}

function toggle(bonds, edge) {
  if (bonds.includes(edge)) {
    return bonds.filter(bond => bond !== edge).join(',');
  }
  return [...bonds, edge].sort((a, b) => a - b).join(',');
}

function accumulate(polynomial, key, value) {
  const total = (polynomial.get(key) ?? zero).add(value);
  if (total.numerator === 0n) {
    polynomial.delete(key);
  } else {
    polynomial.set(key, total);
  }
}

function jumpOperator(polynomial) {
  const result = new Map();
  for (const [key, coefficient] of polynomial) {
    const bonds = support(key);
    const scaled = coefficient.multiply(quarter);
    for (const [step, incident] of [[1, 0], [-1, -1]]) {
      // Multiply the spatial difference by (1 + Walsh_incident)/4.
      const shifted = bonds.map(bond => bond + step);
      accumulate(result, key, scaled);
      accumulate(result, shifted.join(','), scaled.negate());
      accumulate(result, toggle(bonds, incident), scaled);
      accumulate(result, toggle(shifted, incident), scaled.negate());
    }
  }
  if (result.has('')) {
    throw new Error('The walk generator should preserve centered functions.');
  }
  return result;
}

function innerProduct(left, right) {
  let sum = zero;
  for (const [key, coefficient] of left) {
    sum = sum.add(coefficient.multiply(right.get(key) ?? zero));
  }
  return sum;
}

function certify(speed, independentFraction, iterationCount) {
  function refreshWeight(key) {
    const excessOrder = new Rational(BigInt(support(key).length - 1));
    return one.add(independentFraction.multiply(excessOrder));
  }

  function positiveGenerator(polynomial) {
    const result = jumpOperator(polynomial);
    for (const [key, coefficient] of polynomial) {
      const diagonalTerm = speed.multiply(refreshWeight(key)).multiply(coefficient);
      accumulate(result, key, diagonalTerm);
    }
    return result;
  }

  const trial = new Map();
  let residual = new Map(drift);
  for (let iteration = 0; iteration < iterationCount; iteration++) {
    for (const [key, coefficient] of residual) {
      const preconditioner = speed.add(one).multiply(refreshWeight(key));
      accumulate(trial, key, coefficient.divide(preconditioner));
    }
    residual = new Map(drift);
    for (const [key, coefficient] of positiveGenerator(trial)) {
      accumulate(residual, key, coefficient.negate());
    }
  }

  let residualEnergy = zero;
  for (const [key, coefficient] of residual) {
    const contribution = coefficient.multiply(coefficient).divide(refreshWeight(key));
    residualEnergy = residualEnergy.add(contribution);
  }
  const functional = half
    .subtract(new Rational(4n).multiply(innerProduct(drift, trial)))
    .add(two.multiply(innerProduct(trial, positiveGenerator(trial))));
  const doubledResidual = two.multiply(residualEnergy);
  return {
    lo: functional.subtract(doubledResidual.divide(speed)),
    hi: functional.subtract(doubledResidual.divide(speed.add(two)))
  };
}

const display = interval => [interval.lo.decimal(false), interval.hi.decimal(true)];

function report(speedInteger) {
  const speed = new Rational(speedInteger);
  const global = certify(speed, zero, 10);
  const halfGlobal = certify(speed, half, 10);
  const independent = certify(speed, one, 10);
  const cube = new Rational(speedInteger ** 3n);
  const scaledGap = {
    lo: independent.lo.subtract(global.hi).multiply(cube),
    hi: independent.hi.subtract(global.lo).multiply(cube)
  };
  return {
    mu: Number(speedInteger),
    global: display(global),
    interpolated: display(halfGlobal),
    independent: display(independent),
    scaled_gap: display(scaledGap),
    disjoint: global.hi.below(halfGlobal.lo) && halfGlobal.hi.below(independent.lo)
  };
}

const rates = [1n, 2n, 4n, 16n, 32n, 64n, 128n];
console.log(JSON.stringify(rates.map(report), null, 2));

