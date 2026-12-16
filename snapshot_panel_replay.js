'use strict';

const {readFileSync} = require('node:fs');
const {join} = require('node:path');
const baseline = JSON.parse(readFileSync(join(__dirname, 'snapshot_panel_exact_baseline.json'), 'utf8'));
const protocols = [
  {name: 'global', theta: 0},
  {name: 'interpolated', theta: 0.5},
  {name: 'independent', theta: 1}
];
const speeds = [1, 2, 4];
const sampleSizes = [4096, 65536, 524288];
const repeats = 24;
const seedBase = 20261216;

function makeRandom(seed) {
  let state = seed >>> 0;
  return () => {
    state = (state + 0x6D2B79F5) >>> 0;
    let value = Math.imul(state ^ (state >>> 15), state | 1);
    value ^= value + Math.imul(value ^ (value >>> 7), value | 61);
    return ((value ^ (value >>> 14)) >>> 0) / 4294967296;
  };
}

function buildBasis(k) {
  const radius = 2 * k + 2;
  const bondCount = 2 * radius;
  const size = 1 << bondCount;
  const degrees = new Uint8Array(size);
  const supportIndex = new Int32Array(size).fill(-1);
  const masks = [];
  for (let mask = 1; mask < size; mask++) {
    degrees[mask] = degrees[mask >> 1] + (mask & 1);
    if (degrees[mask] <= k) {
      supportIndex[mask] = masks.length;
      masks.push(mask);
    }
  }

  const startBond = 1 << radius;
  const previousBond = 1 << (radius - 1);
  const drift = new Float64Array(masks.length);
  drift[supportIndex[startBond]] = 1 / 4;
  drift[supportIndex[previousBond]] = -1 / 4;

  // Pad by one bond at each end to keep the exact one-step spillover of B.
  // Quarter units allow exact checks on the compressed walk generator.
  const extensions = masks.map((mask) => {
    const padded = mask << 1;
    const entries = new Map();
    function add(targetMask, weight) {
      entries.set(targetMask, (entries.get(targetMask) ?? 0) + weight);
    }
    add(padded, 2);
    add(padded ^ (startBond << 1), 1);
    add(padded ^ (previousBond << 1), 1);
    add(padded << 1, -1);
    add((padded << 1) ^ (startBond << 1), -1);
    add(padded >> 1, -1);
    add((padded >> 1) ^ (previousBond << 1), -1);
    if ((entries.get(0) ?? 0) !== 0) {
      throw new Error('The walk generator must preserve centered functions.');
    }
    return entries;
  });
  const outsideIndex = new Map();
  const outsideColumns = [];
  const columns = extensions.map((entries) => {
    const inside = new Map();
    const outside = [];
    for (const [mask, weight] of entries) {
      if (weight === 0) {
        continue;
      }
      const row = mask & 1 || mask >= size * 2 ? -1 : supportIndex[mask >> 1];
      if (row >= 0) {
        inside.set(row, weight);
      } else {
        if (!outsideIndex.has(mask)) {
          outsideIndex.set(mask, outsideIndex.size);
        }
        outside.push([outsideIndex.get(mask), weight / 4]);
      }
    }
    outsideColumns.push(outside);
    return inside;
  });
  const offsets = new Int32Array(masks.length + 1);
  const rows = [];
  const weights = [];
  for (const [column, entries] of columns.entries()) {
    for (const [row, weight] of entries) {
      if ((columns[row].get(column) ?? 0) !== weight) {
        throw new Error('The compressed walk generator must be symmetric.');
      }
      if (weight !== 0) {
        rows.push(row);
        weights.push(weight / 4);
      }
    }
    offsets[column + 1] = rows.length;
  }
  return {k, bondCount, size, masks, degrees, drift, offsets, rows, weights,
    outsideColumns, outsideCount: outsideIndex.size};
}

function walshTransform(counts) {
  const result = counts.slice();
  for (let step = 1; step < result.length; step *= 2) {
    for (let begin = 0; begin < result.length; begin += 2 * step) {
      for (let index = begin; index < begin + step; index++) {
        const left = result[index];
        const right = result[index + step];
        result[index] = left + right;
        result[index + step] = left - right;
      }
    }
  }
  return result;
}

function estimateRefreshWeights(basis, histogram, sampleCount) {
  const correlations = walshTransform(histogram);
  if (correlations[0] !== sampleCount) {
    throw new Error('The transformed histogram must reproduce the sample count.');
  }
  const simultaneousThreshold = Math.sqrt(2 * Math.log(2 * basis.masks.length * protocols.length / 0.05) / sampleCount);
  const estimate = [];
  const lower = [];
  const upper = [];
  for (const mask of basis.masks) {
    const degree = basis.degrees[mask];
    const minimum = Math.exp(-degree / basis.k);
    const maximum = Math.exp(-1 / basis.k);
    function weight(mean) {
      const clipped = Math.min(maximum, Math.max(minimum, mean));
      return degree === 1 ? 1 : -basis.k * Math.log(clipped);
    }
    const mean = correlations[mask] / sampleCount;
    estimate.push(weight(mean));
    lower.push(weight(mean + simultaneousThreshold));
    upper.push(weight(mean - simultaneousThreshold));
  }
  return {estimate, lower, upper};
}

function drawSample(basis, theta, rng) {
  // Lag s=1/(k*mu). A global refresh gives independent fair sign products.
  if (rng() < -Math.expm1(-(1 - theta) / basis.k)) {
    return Math.floor(rng() * basis.size);
  }
  const negativeProbability = -Math.expm1(-theta / basis.k) / 2;
  let mask = 0;
  for (let bond = 0; bond < basis.bondCount; bond++) {
    if (rng() < negativeProbability) {
      mask |= 1 << bond;
    }
  }
  return mask;
}

function dot(left, right) {
  let sum = 0;
  for (let index = 0; index < left.length; index++) {
    sum += left[index] * right[index];
  }
  return sum;
}

function diffusivity(mu, basis, refreshWeights, bounds) {
  const {drift, offsets, weights, rows} = basis;
  const inverseRoots = refreshWeights.map(value => 1 / Math.sqrt(value));
  function multiply(vector) {
    const result = vector.map(value => mu * value);
    for (let column = 0; column < vector.length; column++) {
      for (let entry = offsets[column]; entry < offsets[column + 1]; entry++) {
        const row = rows[entry];
        result[row] += weights[entry] * inverseRoots[row] * inverseRoots[column] * vector[column];
      }
    }
    return result;
  }

  const trial = new Float64Array(drift.length);
  const residual = drift.slice();
  let direction = residual.slice();
  let residualSquared = dot(residual, residual);
  for (let iteration = 0; residualSquared > 1e-26 && iteration < 200; iteration++) {
    const image = multiply(direction);
    const step = residualSquared / dot(direction, image);
    for (let index = 0; index < trial.length; index++) {
      trial[index] += step * direction[index];
      residual[index] -= step * image[index];
    }
    const nextSquared = dot(residual, residual);
    const weight = nextSquared / residualSquared;
    direction = residual.map((entry, index) => entry + weight * direction[index]);
    residualSquared = nextSquared;
  }
  const actualResidual = multiply(trial).map((value, index) => drift[index] - value);
  const residualNorm = Math.sqrt(dot(actualResidual, actualResidual));
  if (residualNorm > 1e-12) {
    throw new Error('Conjugate gradient failed its explicit residual check.');
  }
  const result = {
    variance: 0.5 - 2 * dot(drift, trial),
    residual_norm: residualNorm,
    residual_variance_bound: 2 * Math.sqrt(dot(drift, drift)) * residualNorm / mu
  };
  if (bounds) {
    // Convert the preconditioned trial and residual back to μA+B coordinates.
    const unscaled = trial.map((value, index) => value * inverseRoots[index]);
    const projectedResidual = actualResidual.map((value, index) => value / inverseRoots[index]);
    const outsideImage = new Float64Array(basis.outsideCount);
    let upperFunctional = dot(drift, unscaled) + dot(unscaled, projectedResidual);
    let lowerFunctional = upperFunctional;
    let projectedErrorSquared = 0;
    for (let index = 0; index < unscaled.length; index++) {
      const value = unscaled[index];
      for (const [row, weight] of basis.outsideColumns[index]) {
        outsideImage[row] += weight * value;
      }
      const below = refreshWeights[index] - bounds.lower[index];
      const above = bounds.upper[index] - refreshWeights[index];
      upperFunctional += mu * below * value ** 2;
      lowerFunctional -= mu * above * value ** 2;
      projectedErrorSquared += (
        Math.abs(projectedResidual[index]) + mu * Math.max(below, above) * Math.abs(value)
      ) ** 2;
    }
    // R=μA+B >= μ on centered functions gives the residual energy bound.
    const residualEnergy = (projectedErrorSquared + dot(outsideImage, outsideImage)) / mu;
    result.trial_interval_95_percent = [
      0.5 - 2 * (upperFunctional + residualEnergy),
      0.5 - 2 * lowerFunctional
    ];
  }
  return result;
}

function quantile(values, level) {
  const sorted = [...values].sort((left, right) => left - right);
  const position = level * (sorted.length - 1);
  const first = Math.floor(position);
  return sorted[first] + (position - first) * (sorted[Math.ceil(position)] - sorted[first]);
}

function confidenceRadius(mu, k, supports, sampleCount) {
  const rho = (Math.sqrt(mu + 2) - Math.sqrt(mu)) / (Math.sqrt(mu + 2) + Math.sqrt(mu));
  const truncation = rho ** (2 * k) / mu;
  const sampling = Math.E * k / (2 * mu ** 2) * Math.sqrt(2 * Math.log(2 * supports / 0.05) / sampleCount);
  return {truncation, sampling, total: truncation + sampling};
}

const results = [];
for (const k of [1, 2, 3]) {
  const basis = buildBasis(k);
  for (const [protocolIndex, {name, theta}] of protocols.entries()) {
    const trueWeights = basis.masks.map(mask => 1 + theta * (basis.degrees[mask] - 1));
    const population = speeds.map(mu => diffusivity(mu, basis, trueWeights));
    const fits = sampleSizes.map(() => []);
    for (let repeat = 0; repeat < repeats; repeat++) {
      const seed = seedBase + 1000000 * k + 100000 * protocolIndex + repeat;
      const rng = makeRandom(seed);
      const histogram = new Int32Array(basis.size);
      let count = 0;
      for (const [sampleIndex, sampleCount] of sampleSizes.entries()) {
        while (count < sampleCount) {
          histogram[drawSample(basis, theta, rng)]++;
          count++;
        }
        const {estimate, lower, upper} = estimateRefreshWeights(basis, histogram, sampleCount);
        fits[sampleIndex].push({
          seed,
          values: speeds.map((mu) => {
            const {truncation} = confidenceRadius(mu, k, basis.masks.length, sampleCount);
            const lowerFit = diffusivity(mu, basis, lower);
            const upperFit = diffusivity(mu, basis, upper);
            return {
              ...diffusivity(mu, basis, estimate, {lower, upper}),
              monotone_interval_95_percent: [
                lowerFit.variance - truncation - lowerFit.residual_variance_bound,
                upperFit.variance + upperFit.residual_variance_bound
              ]
            };
          })
        });
      }
    }
    for (const [muIndex, mu] of speeds.entries()) {
      const [lower, upper] = baseline.find(entry => entry.mu === mu)[name].map(Number);
      const midpoint = (lower + upper) / 2;
      for (const [sampleIndex, sampleCount] of sampleSizes.entries()) {
        const estimates = fits[sampleIndex].map(({seed, values}) => ({seed, ...values[muIndex]}));
        const samplingErrors = estimates.map(entry => Math.abs(entry.variance - population[muIndex].variance));
        const totalErrors = estimates.map(entry => Math.abs(entry.variance - midpoint));
        results.push({
          protocol: name, independent_fraction: theta, k, mu, lag: 1 / (k * mu),
          bond_count: basis.bondCount, support_count: basis.masks.length, sample_count: sampleCount,
          certified_interval: [lower, upper], population_compression: population[muIndex],
          compression_error_midpoint: population[muIndex].variance - midpoint,
          median_abs_sampling_error: quantile(samplingErrors, 0.5),
          p90_abs_sampling_error: quantile(samplingErrors, 0.9),
          median_abs_total_error_midpoint: quantile(totalErrors, 0.5),
          p90_abs_total_error_midpoint: quantile(totalErrors, 0.9),
          theoretical_radius_95_percent: confidenceRadius(mu, k, basis.masks.length, sampleCount),
          estimates
        });
      }
    }
  }
}
console.log(JSON.stringify({p: 0.5, repeats, seedBase, results}, null, 2));
