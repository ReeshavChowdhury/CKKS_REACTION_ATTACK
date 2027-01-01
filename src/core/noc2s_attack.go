package main

import (
	"fmt"
	"math"
	"math/cmplx"
	"math/rand"
	"sort"
	"sync/atomic"

	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/ring"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

// radix2FFT computes the in-place Cooley-Tukey FFT (invert=false) or IFFT (invert=true) of length N (power of 2).
func radix2FFT(a []complex128, invert bool) {
	n := len(a)
	for i, j := 1, 0; i < n; i++ {
		bit := n >> 1
		for ; j&bit != 0; bit >>= 1 {
			j ^= bit
		}
		j ^= bit
		if i < j {
			a[i], a[j] = a[j], a[i]
		}
	}
	for length := 2; length <= n; length <<= 1 {
		ang := -2.0 * math.Pi / float64(length)
		if invert {
			ang = -ang
		}
		wlen := cmplx.Exp(complex(0, ang))
		for i := 0; i < n; i += length {
			w := complex(1, 0)
			half := length >> 1
			for j := 0; j < half; j++ {
				u := a[i+j]
				v := a[i+j+half] * w
				a[i+j] = u + v
				a[i+j+half] = u - v
				w *= wlen
			}
		}
	}
	if invert {
		invN := complex(1.0/float64(n), 0)
		for i := range a {
			a[i] *= invN
		}
	}
}

// negacyclicDFT computes s(zeta_k) for k = 0..N/2-1 where zeta_k = exp(-i*pi*(2k+1)/N).
func negacyclicDFT(s []float64) []complex128 {
	N := len(s)
	buf := make([]complex128, N)
	for j := 0; j < N; j++ {
		ang := -math.Pi * float64(j) / float64(N)
		buf[j] = complex(s[j], 0) * cmplx.Exp(complex(0, ang))
	}
	radix2FFT(buf, false)
	return buf[:N/2]
}

// negacyclicIDFT computes the inverse of negacyclicDFT back to R^N.
func negacyclicIDFT(z []complex128) []float64 {
	half := len(z)
	N := 2 * half
	buf := make([]complex128, N)
	for k := 0; k < half; k++ {
		buf[k] = z[k]
		buf[N-1-k] = cmplx.Conj(z[k])
	}
	radix2FFT(buf, true)
	out := make([]float64, N)
	for j := 0; j < N; j++ {
		ang := math.Pi * float64(j) / float64(N)
		out[j] = real(buf[j] * cmplx.Exp(complex(0, ang)))
	}
	return out
}

// runNoC2SSparseBIHT recovers a sparse ternary secret of weight h in ZERO Galois keys
// using only 1-bit sign queries on M = min(N/2, 8*h) Fourier slots via Binary Iterative Hard Thresholding (BIHT).
// Note: Lattigo's Decode slot k corresponds to DFT frequency bitReverse(k, logSlots) (conjugate-symmetric).
// Using M = N/2 slots or mapping slotIdx -> freqIdx via bitReverse(slotIdx, logSlots) aligns exactly!
func runNoC2SSparseBIHT(
	params ckks.Parameters,
	pk *rlwe.PublicKey,
	sk *rlwe.SecretKey,
	ct1 *rlwe.Ciphertext,
	h int,
	bihtC float64,
	workers int,
	trueSecret []int,
) (recovered []int, totalQueries int) {
	N := params.N()
	slots := params.MaxSlots()
	evk := rlwe.NewMemEvaluationKeySet(nil)

	M := 8 * h
	if bihtC > 0 {
		M = int(math.Round(bihtC * float64(h)))
	} else if M < 384 {
		M = 384
	}
	if M > slots {
		M = slots
	}
	if M < 1 {
		M = 1
	}
	// Pick M random distinct slots (deterministic permutation).
	rng := rand.New(rand.NewSource(42))
	perm := rng.Perm(slots)
	chosenSlots := perm[:M]
	sort.Ints(chosenSlots)

	// Optimal disk radius R for 1-bit sign test at t = 0.
	sigma := math.Sqrt(float64(h) / 2.0)
	ymax := 4.5 * sigma
	deltaF := math.Exp2(float64(params.LogDefaultScale()))
	R := math.Sqrt(ymax * 3.5 * deltaF / (2.0 * math.Sqrt(float64(N))))
	maxR := deltaF / (16.0 * math.Sqrt(float64(N)))
	if R > maxR {
		R = maxR
	}
	invR := 1.0 / R
	avgCurv := (sigma * sigma) / (2.0 * R)

	yRe := make([]float64, M)
	yIm := make([]float64, M)
	var qCount atomic.Int64

	runPool(workers, M, func(wid int) *OracleWorker {
		return newOracleWorker(params, evk, pk, sk, ct1.Level())
	}, func(w *OracleWorker, idx int) {
		slotIdx := chosenSlots[idx]
		// Re(z) <= 0  <=>  y = -1;  Re(z) > 0  <=>  y = +1
		okRe, err := w.complexDiskOracle(ct1, slotIdx, complex(invR, 0), complex(avgCurv*invR-1.0, 0))
		if err != nil {
			panic(err)
		}
		if okRe {
			yRe[idx] = -1.0
		} else {
			yRe[idx] = +1.0
		}
		okIm, err := w.complexDiskOracle(ct1, slotIdx, complex(invR, 0), complex(0, avgCurv*invR-1.0))
		if err != nil {
			panic(err)
		}
		if okIm {
			yIm[idx] = -1.0
		} else {
			yIm[idx] = +1.0
		}
		qCount.Add(int64(2 * w.majority))
	})

	// Map Lattigo slot index k (zeta^{5^k mod 2N}) to negacyclicDFT frequency index f in [0, N/2-1].
	// Note: negacyclicDFT evaluates at exp(-i*pi*(2f+1)/N).
	// If pow5 = 5^k mod 2N:
	//   - pow5 < N  => zeta^{+pow5} = conj(exp(-i*pi*pow5/N)), so f = (pow5 - 1)/2, conj = true
	//   - pow5 > N  => 2N - pow5 < N, zeta^{+pow5} = exp(-i*pi*(2N-pow5)/N), so f = (2N - pow5 - 1)/2, conj = false
	twoN := 2 * N
	slotFreq := make([]int, slots)
	slotConj := make([]bool, slots)
	pow5 := 1
	for k := 0; k < slots; k++ {
		if pow5 < N {
			slotFreq[k] = (pow5 - 1) / 2
			slotConj[k] = true
		} else {
			slotFreq[k] = (twoN - pow5 - 1) / 2
			slotConj[k] = false
		}
		pow5 = (pow5 * 5) % twoN
	}

	// BIHT iterations using fast pure-float64 negacyclicDFT / negacyclicIDFT!
	x := make([]float64, N)
	gradZ := make([]complex128, slots)
	type idxVal struct {
		idx int
		abs float64
	}
	ranked := make([]idxVal, N)
	const step = 0.05
	for it := 0; it < 200; it++ {
		zx := negacyclicDFT(x)
		for i := range gradZ {
			gradZ[i] = 0
		}
		for idx, slotIdx := range chosenSlots {
			f := slotFreq[slotIdx]
			zVal := zx[f]
			if slotConj[slotIdx] {
				zVal = cmplx.Conj(zVal)
			}
			sRe := 1.0
			if real(zVal) < 0 {
				sRe = -1.0
			} else if real(zVal) == 0 {
				sRe = 0
			}
			sIm := 1.0
			if imag(zVal) < 0 {
				sIm = -1.0
			} else if imag(zVal) == 0 {
				sIm = 0
			}
			res := complex(yRe[idx]-sRe, yIm[idx]-sIm)
			if slotConj[slotIdx] {
				res = cmplx.Conj(res)
			}
			gradZ[f] = res
		}
		grad := negacyclicIDFT(gradZ)
		for j := 0; j < N; j++ {
			x[j] += step * grad[j]
			ranked[j] = idxVal{idx: j, abs: math.Abs(x[j])}
		}
		sort.Slice(ranked, func(i, j int) bool { return ranked[i].abs > ranked[j].abs })
		for j := h; j < N; j++ {
			x[ranked[j].idx] = 0
		}
	}

	recovered = make([]int, N)
	for j := 0; j < N; j++ {
		if x[j] > 0 {
			recovered[j] = 1
		} else if x[j] < 0 {
			recovered[j] = -1
		}
	}
	fmt.Printf("NOC2S_BIHT h=%d M_slots=%d queries=%d (%.3f*N) galois_keys=0\n",
		h, M, qCount.Load(), float64(qCount.Load())/float64(N))
	return recovered, int(qCount.Load())
}

// runNoC2SFourierAttack recovers the CKKS secret key directly from ct1 = (-pk[0], -pk[1] + Delta)
// WITHOUT CoeffsToSlots, WITHOUT ANY Galois keys, WITHOUT ANY bootstrapping keys,
// WITHOUT ANY relinearization key, and with ONLY 1 multiplicative level (2 primes in LogQ)!
//
// Each complex slot z_k = s(zeta_{pi(k)}) - e(zeta_{pi(k)})/Delta is localized along its
// real and imaginary axes via large-radius 2D disk queries |z_k - (t - R)| <= R and
// |z_k - i*(t - R)| <= R using uniform-width quantization + probability-weighted bisection.
// Finally, Lattigo's own Encoder computes the exact inverse canonical embedding back to Z^N!
func runNoC2SFourierAttack(
	params ckks.Parameters,
	pk *rlwe.PublicKey,
	sk *rlwe.SecretKey,
	ct1 *rlwe.Ciphertext,
	secCfg SecretConfig,
	stepFrac float64,
	useDR bool,
	workers int,
	hybridSkipK int,
	exportPath string,
	trueSecret []int,
) (recovered []int, totalQueries int, maxCoeffErr float64, uncertainIdx []int) {
	N := params.N()
	slots := params.MaxSlots()
	evk := rlwe.NewMemEvaluationKeySet(nil) // ZERO relin key, ZERO Galois keys!

	// Expected variance of each real/imag Fourier coordinate Re(s(zeta_k)), Im(s(zeta_k)).
	var varCoeff float64
	switch secCfg.Kind {
	case "bernoulli":
		varCoeff = secCfg.P
	case "fixed":
		varCoeff = float64(secCfg.H) / float64(N)
	case "gaussian":
		varCoeff = secCfg.Sigma * secCfg.Sigma
	}
	sigma := math.Sqrt(float64(N) * varCoeff / 2.0)
	if stepFrac <= 0 {
		stepFrac = 0.45 // ~3.29*N queries, 0 errors across N=4096 and N=16384
	}
	W := stepFrac * sigma

	// Optimal large disk radius R balancing disk curvature ymax^2/(2R) against
	// CKKS encoding noise R * ymax * sqrt(N) / (3.5 * Delta).
	// R_opt = sqrt(ymax * 3.5 * Delta / (2 * sqrt(N))).
	ymax := 4.5 * sigma
	deltaF := math.Exp2(float64(params.LogDefaultScale()))
	R := math.Sqrt(ymax * 3.5 * deltaF / (2.0 * math.Sqrt(float64(N))))
	// Clamp R so 1/R still encodes cleanly well above rounding floor.
	maxR := deltaF / (16.0 * math.Sqrt(float64(N)))
	if R > maxR {
		R = maxR
	}

	// Uniform-width bins k in [-K, K], bin k = [(k-0.5)*W, (k+0.5)*W].
	K := int(math.Ceil(6.5 * sigma / W))
	numBins := 2*K + 1
	invS2 := 1.0 / (sigma * math.Sqrt2)
	cdf := func(x float64) float64 {
		return 0.5 * (1.0 + math.Erf(x*invS2))
	}
	probs := make([]float64, numBins)
	tot := 0.0
	for k := -K; k <= K; k++ {
		lo := (float64(k) - 0.5) * W
		hi := (float64(k) + 0.5) * W
		if k == -K {
			lo = -1e12
		}
		if k == K {
			hi = 1e12
		}
		p := cdf(hi) - cdf(lo)
		if p < 1e-15 {
			p = 1e-15
		}
		probs[k+K] = p
		tot += p
	}
	for i := range probs {
		probs[i] /= tot
	}
	prefix := buildPrefixProbs(probs)

	// Half-plane oracle via large-radius 2D disk:
	//   Re(z_k) <= t  <==>  |(z_k - (t - R)) / R| <= 1  <==>  |(1/R)*z_k - (t/R - 1)| <= 1
	//   Im(z_k) <= t  <==>  |(z_k - i*(t - R)) / R| <= 1 <==> |(1/R)*z_k - i*(t/R - 1)| <= 1
	// Note: because |(x - (t-R)) + i*y| <= R is slightly stricter by y^2/(2R) (~0.01-0.25 << W),
	// shifting t by +0.5*sigma^2/(2R) (average curvature) makes it unbiased!
	avgCurv := (sigma * sigma) / (2.0 * R)

	bisectAxis := func(w *OracleWorker, slotIdx int, isImag bool) (float64, int, error) {
		lo, hi := 0, numBins-1
		q := 0
		invR := 1.0 / R
		for lo < hi {
			total := prefix[hi+1] - prefix[lo]
			target := prefix[lo] + 0.5*total
			l, r := lo, hi-1
			for l < r {
				m := l + (r-l)/2
				if prefix[m+1] < target {
					l = m + 1
				} else {
					r = m
				}
			}
			mid := l
			if l > lo && math.Abs(prefix[l]-target) < math.Abs(prefix[l+1]-target) {
				mid = l - 1
			}
			// Threshold between bin (mid-K) and bin (mid+1-K):
			thresh := (float64(mid-K) + 0.5)*W + avgCurv
			var alpha, offset complex128
			if !isImag {
				alpha = complex(invR, 0)
				offset = complex(thresh*invR-1.0, 0)
			} else {
				alpha = complex(invR, 0)
				offset = complex(0, thresh*invR-1.0)
			}
			ok, err := w.complexDiskOracle(ct1, slotIdx, alpha, offset)
			if err != nil {
				return 0, q, err
			}
			q++
			if ok {
				hi = mid
			} else {
				lo = mid + 1
			}
		}
		binCenter := float64(lo-K) * W
		return binCenter, q, nil
	}

	// Parallel query over all N/2 complex slots (both real and imag axes).
	zHat := make([]complex128, slots)
	loR := make([]float64, slots)
	hiR := make([]float64, slots)
	loI := make([]float64, slots)
	hiI := make([]float64, slots)
	var qCount atomic.Int64
	runPool(workers, slots, func(wid int) *OracleWorker {
		return newOracleWorker(params, evk, pk, sk, ct1.Level())
	}, func(w *OracleWorker, slotIdx int) {
		reVal, q1, err := bisectAxis(w, slotIdx, false)
		if err != nil {
			panic(err)
		}
		imVal, q2, err := bisectAxis(w, slotIdx, true)
		if err != nil {
			panic(err)
		}
		loR[slotIdx], hiR[slotIdx] = reVal-0.5*W, reVal+0.5*W
		loI[slotIdx], hiI[slotIdx] = imVal-0.5*W, imVal+0.5*W
		// Wiener shrinkage factor for minimum MSE quantization estimate.
		shrink := (sigma * sigma) / (sigma*sigma + (W*W)/12.0)
		zHat[slotIdx] = complex(reVal*shrink, imVal*shrink)
		qCount.Add(int64((q1 + q2) * w.majority))
	})

	// Exact inverse canonical embedding using Lattigo's own Encoder (matches Decode permutation 100%).
	enc := ckks.NewEncoder(params)
	pt := ckks.NewPlaintext(params, ct1.Level())
	pt.MetaData.IsBatched = true
	pt.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: params.LogMaxSlots()}
	// Encode at high scale (2^24) so rounding inside Encode is < 1e-7.
	encScale := math.Exp2(24.0)
	pt.Scale = rlwe.NewScale(encScale)
	ringQ := params.RingQ().AtLevel(ct1.Level())
	q0 := ringQ.SubRings[0].Modulus

	encodeIDFT := func(z []complex128) []float64 {
		pt.Scale = rlwe.NewScale(encScale)
		if err := enc.Encode(z, pt); err != nil {
			panic(err)
		}
		poly := pt.Value.CopyNew()
		if pt.IsNTT {
			ringQ.INTT(*poly, *poly)
		}
		if pt.IsMontgomery {
			ringQ.IMForm(*poly, *poly)
		}
		out := make([]float64, N)
		for i := 0; i < N; i++ {
			raw := poly.Coeffs[0][i]
			var centered int64
			if raw > q0/2 {
				centered = -int64(q0 - raw)
			} else {
				centered = int64(raw)
			}
			out[i] = float64(centered) / encScale
		}
		return out
	}

	sFloat := encodeIDFT(zHat)

	// Optional Douglas-Rachford alternating projections between freq box [lo, hi] and time box [-Bound, Bound]^N.
	if useDR {
		decodeDFT := func(x []float64) []complex128 {
			for limb := 0; limb <= ct1.Level(); limb++ {
				q := ringQ.SubRings[limb].Modulus
				for i := 0; i < N; i++ {
					v := int64(math.Round(x[i] * encScale))
					if v >= 0 {
						pt.Value.Coeffs[limb][i] = uint64(v) % q
					} else {
						pt.Value.Coeffs[limb][i] = (q - (uint64(-v) % q)) % q
					}
				}
			}
			pt.IsNTT = false
			pt.IsMontgomery = false
			ringQ.NTT(pt.Value, pt.Value)
			ringQ.MForm(pt.Value, pt.Value)
			pt.IsNTT = true
			pt.IsMontgomery = true
			out := make([]complex128, slots)
			if err := enc.Decode(pt, out); err != nil {
				panic(err)
			}
			return out
		}
		bnd := float64(secCfg.Bound)
		y := make([]float64, N)
		copy(y, sFloat)
		x1 := make([]float64, N)
		ref := make([]float64, N)
		for it := 0; it < 60; it++ {
			for i := 0; i < N; i++ {
				v := y[i]
				if v > bnd {
					v = bnd
				} else if v < -bnd {
					v = -bnd
				}
				x1[i] = v
				ref[i] = 2.0*v - y[i]
			}
			zx := decodeDFT(ref)
			for k := 0; k < slots; k++ {
				re, im := real(zx[k]), imag(zx[k])
				if re < loR[k] {
					re = loR[k]
				} else if re > hiR[k] {
					re = hiR[k]
				}
				if im < loI[k] {
					im = loI[k]
				} else if im > hiI[k] {
					im = hiI[k]
				}
				zx[k] = complex(re, im)
			}
			x2 := encodeIDFT(zx)
			for i := 0; i < N; i++ {
				y[i] += x2[i] - x1[i]
			}
		}
		for i := 0; i < N; i++ {
			v := y[i]
			if v > bnd {
				v = bnd
			} else if v < -bnd {
				v = -bnd
			}
			sFloat[i] = v
		}
	}

	recovered = make([]int, N)
	for i := 0; i < N; i++ {
		v := sFloat[i]
		r := int(math.Round(v))
		if r > secCfg.Bound {
			r = secCfg.Bound
		} else if r < -secCfg.Bound {
			r = -secCfg.Bound
		}
		recovered[i] = r
		if trueSecret != nil {
			errMag := math.Abs(v - float64(trueSecret[i]))
			if errMag > maxCoeffErr {
				maxCoeffErr = errMag
			}
		}
	}

	// Optional hybrid cleanup export: select top hybridSkipK coordinates closest to half-integer boundaries.
	if hybridSkipK > 0 && exportPath != "" {
		type score struct {
			idx  int
			dist float64
		}
		scores := make([]score, N)
		for i := 0; i < N; i++ {
			v := sFloat[i]
			// Distance to nearest rounding boundary (k + 0.5).
			d := math.Abs((v - math.Floor(v)) - 0.5)
			scores[i] = score{idx: i, dist: d}
		}
		sort.Slice(scores, func(i, j int) bool { return scores[i].dist < scores[j].dist })
		uncertainIdx = make([]int, hybridSkipK)
		for i := 0; i < hybridSkipK; i++ {
			uncertainIdx[i] = scores[i].idx
		}
		sort.Ints(uncertainIdx)
		modeLabel := "ternary"
		if err := exportMultiLimbLWE(params, pk, uncertainIdx, recovered, trueSecret, modeLabel, exportPath); err != nil {
			panic(err)
		}
	}

	fmt.Printf("NOC2S_INFO sigma=%.2f W=%.2f (%.2f*sigma) R=%.1f bins=%d max_coeff_err=%.3f\n",
		sigma, W, stepFrac, R, numBins, maxCoeffErr)
	return recovered, int(qCount.Load()), maxCoeffErr, uncertainIdx
}
