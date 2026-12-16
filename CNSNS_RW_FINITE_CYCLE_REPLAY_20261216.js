const cycleLength = 5;
const lastBit = 1 << (cycleLength - 1);
const numberOfNonemptySupports = (1 << cycleLength) - 1;
const supports = Array.from({ length: numberOfNonemptySupports }, (_, i) => i + 1);

function rotateSupport(support, direction) {
  if (direction === 1) {
    return ((support << 1) & numberOfNonemptySupports) | (support >> (cycleLength - 1));
  }
  return (support >> 1) | ((support & 1) << (cycleLength - 1));
}

function determinant(matrix) {
  const entries = matrix.map(row => row.slice());
  let previousPivot = 1n;
  for (let k = 0; k < entries.length - 1; k++) {
    const pivot = entries[k][k];
    if (pivot === 0n) {
      throw new Error("A leading principal minor is zero");
    }
    for (let i = k + 1; i < entries.length; i++) {
      for (let j = k + 1; j < entries.length; j++) {
        const numerator = entries[i][j] * pivot - entries[i][k] * entries[k][j];
        if (numerator % previousPivot !== 0n) {
          throw new Error("Fraction-free elimination requires exact division");
        }
        entries[i][j] = numerator / previousPivot;
      }
      entries[i][k] = 0n;
    }
    previousPivot = pivot;
  }
  return entries.at(-1).at(-1);
}

function gcd(numerator, denominator) {
  return denominator === 0n ? numerator : gcd(denominator, numerator % denominator);
}

function currentVariance(refreshSpeed, eightTimesPerturbation) {
  // At p=1/2 the functions w_S are signs, one for each Walsh support.
  // The matrix stores 8 * (refreshSpeed * A + B) in that basis.
  const matrix = supports.map(() => supports.map(() => 0n));
  const signedDrift = supports.map(support => {
    if (support === 1) return 1n;
    if (support === lastBit) return -1n;
    return 0n;
  });
  for (const support of supports) {
    let eightTimesRate = 0;
    for (let edge = 0; edge < cycleLength; edge++) {
      const first = 1 << edge;
      const second = 1 << ((edge + 1) % cycleLength);
      if (support & first) eightTimesRate += 2 + eightTimesPerturbation;
      if (support & second) eightTimesRate += 2 + eightTimesPerturbation;
      if (support & (first | second)) eightTimesRate += 2 - eightTimesPerturbation;
    }
    matrix[support - 1][support - 1] += BigInt(refreshSpeed * eightTimesRate);
    for (const direction of [1, -1]) {
      const rotated = rotateSupport(support, direction);
      const gatingEdge = direction === 1 ? 1 : lastBit;
      for (const [target, weight] of [
        [support, 2n],
        [rotated, -2n],
        [support ^ gatingEdge, 2n],
        [rotated ^ gatingEdge, -2n],
      ]) {
        if (target !== 0) matrix[target - 1][support - 1] += weight;
      }
    }
  }
  if (!matrix.every((row, i) => row.every((value, j) => value === matrix[j][i]))) {
    throw new Error("The reversible generator should be symmetric");
  }

  const denominator = determinant(matrix);
  // The bordered determinant equals -det(matrix) times the inverse quadratic form.
  const bordered = matrix.map((row, i) => [...row, signedDrift[i]]);
  bordered.push([...signedDrift, 0n]);
  const numerator = denominator + 2n * determinant(bordered);
  const divisor = gcd(numerator, 2n * denominator);
  return { numerator: numerator / divisor, denominator: 2n * denominator / divisor };
}

function report(refreshSpeed) {
  const base = currentVariance(refreshSpeed, 0);
  const modified = currentVariance(refreshSpeed, 1);
  const differenceNumerator =
    modified.numerator * base.denominator - base.numerator * modified.denominator;
  const differenceDenominator = modified.denominator * base.denominator;
  const divisor = gcd(differenceNumerator, differenceDenominator);
  if (differenceNumerator <= 0n) {
    throw new Error("Expected a strictly positive difference");
  }
  return {
    refreshSpeed,
    baseVariance: `${base.numerator}/${base.denominator}`,
    modifiedVariance: `${modified.numerator}/${modified.denominator}`,
    exactDifference: `${differenceNumerator / divisor}/${differenceDenominator / divisor}`,
    scaledDifference: refreshSpeed ** 3 * Number(differenceNumerator) / Number(differenceDenominator),
  };
}

console.log(JSON.stringify([1, 2, 10, 100].map(report), null, 2));
