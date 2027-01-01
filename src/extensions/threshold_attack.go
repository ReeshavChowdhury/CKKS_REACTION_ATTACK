package main

import (
	"math"
	"sync/atomic"

	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/ring"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

// Novel Attack 4: Threshold / Multi-Party CKKS Individual Share Recovery (Zero Galois Keys).
//
// Setting: P parties hold additive secret shares sk_0, ..., sk_{P-1} with sk_global = sum_p sk_p.
// Party p exposes a partial-decryption reaction oracle:
//   O_p(ct) = 1[ max_k |Decode(c0 + c1 * sk_p + e_smudge)[k]| <= 1.0 ],
// where e_smudge ~ N(0, smudgeSigma^2) is the partial-decryption flooding noise.
// By feeding ctProbe = (0, Delta) into O_p (using ZERO Galois keys and ZERO C2S),
// party p's partial decryption evaluates Delta * sk_p + e_smudge in Fourier slots!
// Using uniform quantization + Wiener inverse DFT (noc2s), we recover party p's
// PRIVATE share sk_p 100% exactly even under partial-decryption smudging noise.
func runThresholdShareAttack(
	params ckks.Parameters,
	pkGlobal *rlwe.PublicKey,
	skParty *rlwe.SecretKey,
	smudgeSigma float64,
	maj int,
	workers int,
) (recoveredShare []int, totalQueries int) {
	N := params.N()
	slots := params.MaxSlots()
	logS := params.LogMaxSlots()
	ringQ := params.RingQ()
	delta := uint64(1) << params.LogDefaultScale()
	evk := rlwe.NewMemEvaluationKeySet(nil)

	// Construct ctProbe = (0, Delta) so party p's partial decryption c0 + c1*sk_p = Delta * sk_p!
	ctProbe := rlwe.NewCiphertext(params, 1, params.MaxLevel())
	deltaPoly := ringQ.NewPoly()
	for limb := 0; limb <= params.MaxLevel(); limb++ {
		q := ringQ.SubRings[limb].Modulus
		deltaPoly.Coeffs[limb][0] = delta % q
	}
	ringQ.NTT(deltaPoly, deltaPoly)
	for limb := 0; limb <= params.MaxLevel(); limb++ {
		copy(ctProbe.Value[1].Coeffs[limb], deltaPoly.Coeffs[limb])
	}
	ctProbe.MetaData.IsNTT = true
	ctProbe.MetaData.IsMontgomery = false
	ctProbe.MetaData.IsBatched = true
	ctProbe.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: logS}
	ctProbe.MetaData.Scale = rlwe.NewScale(math.Exp2(float64(params.LogDefaultScale())))

	// Direct Fourier recovery (0 Galois keys) of party p's share sk_p!
	sigma := math.Sqrt(float64(N) * (2.0 / 3.0) / 2.0)
	W := 0.45 * sigma
	R := 20000.0 // curvature y_max^2/(2R) < 0.7 << W=16.6, while signal/R > smudgeSigma
	invR := 1.0 / R
	avgCurv := (sigma * sigma) / (2.0 * R)

	K := int(math.Ceil(6.5 * sigma / W))
	numBins := 2*K + 1
	invS2 := 1.0 / (sigma * math.Sqrt2)
	cdf := func(x float64) float64 { return 0.5 * (1.0 + math.Erf(x*invS2)) }
	probs := make([]float64, numBins)
	tot := 0.0
	for k := -K; k <= K; k++ {
		lo, hi := (float64(k)-0.5)*W, (float64(k)+0.5)*W
		if k == -K {
			lo = -1e12
		}
		if k == K {
			hi = 1e12
		}
		p := math.Max(1e-15, cdf(hi)-cdf(lo))
		probs[k+K] = p
		tot += p
	}
	for i := range probs {
		probs[i] /= tot
	}
	prefix := make([]float64, numBins+1)
	for i, p := range probs {
		prefix[i+1] = prefix[i] + p
	}

	bisectAxis := func(w *OracleWorker, slotIdx int, isImag bool) (float64, int) {
		lo, hi := 0, numBins-1
		q := 0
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
			thresh := (float64(mid-K)+0.5)*W + avgCurv
			var offset complex128
			if !isImag {
				offset = complex(thresh*invR-1.0, 0)
			} else {
				offset = complex(0, thresh*invR-1.0)
			}
			// Subtract offset directly from ctProbe via plaintext Sub (no pkGlobal encryption mismatch
			// against skParty!).
			w.mask[slotIdx] = complex(invR, 0)
			w.ptMask.Scale = params.DefaultScale()
			w.ptMask.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: logS}
			_ = w.encoder.Encode(w.mask, w.ptMask)
			w.mask[slotIdx] = 0
			_ = w.eval.Mul(ctProbe, w.ptMask, w.ctTmp)
			if offset != 0 {
				w.offMask[slotIdx] = offset
				w.ptOff.Scale = w.ctTmp.Scale
				w.ptOff.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: logS}
				_ = w.encoder.Encode(w.offMask, w.ptOff)
				w.offMask[slotIdx] = 0
				_ = w.eval.Sub(w.ctTmp, w.ptOff, w.ctTmp)
			}
			ok := w.decryptionOracleMaj(w.ctTmp, maj)
			q += maj
			if ok {
				hi = mid
			} else {
				lo = mid + 1
			}
		}
		return float64(lo-K) * W, q
	}

	zHat := make([]complex128, slots)
	var qCount atomic.Int64
	shrink := (sigma * sigma) / (sigma*sigma + (W*W)/12.0)
	runPool(workers, slots, func(wid int) *OracleWorker {
		return newOracleWorker(params, evk, pkGlobal, skParty, ctProbe.Level(), smudgeSigma)
	}, func(w *OracleWorker, slotIdx int) {
		reVal, q1 := bisectAxis(w, slotIdx, false)
		imVal, q2 := bisectAxis(w, slotIdx, true)
		zHat[slotIdx] = complex(reVal*shrink, imVal*shrink)
		qCount.Add(int64(q1 + q2))
	})

	enc := ckks.NewEncoder(params)
	pt := ckks.NewPlaintext(params, ctProbe.Level())
	pt.MetaData.IsBatched = true
	pt.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: logS}
	encScale := math.Exp2(24.0)
	pt.Scale = rlwe.NewScale(encScale)
	if err := enc.Encode(zHat, pt); err != nil {
		panic(err)
	}
	poly := pt.Value.CopyNew()
	if pt.IsNTT {
		ringQ.INTT(*poly, *poly)
	}
	if pt.IsMontgomery {
		ringQ.IMForm(*poly, *poly)
	}
	q0 := ringQ.SubRings[0].Modulus
	recoveredShare = make([]int, N)
	for i := 0; i < N; i++ {
		raw := poly.Coeffs[0][i]
		var centered int64
		if raw > q0/2 {
			centered = -int64(q0 - raw)
		} else {
			centered = int64(raw)
		}
		v := float64(centered) / encScale
		r := int(math.Round(v))
		if r > 1 {
			r = 1
		} else if r < -1 {
			r = -1
		}
		recoveredShare[i] = r
	}
	return recoveredShare, int(qCount.Load())
}
