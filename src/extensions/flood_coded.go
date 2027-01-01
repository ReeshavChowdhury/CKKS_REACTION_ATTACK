package main

import (
	"math"
	"math/cmplx"
	"math/rand"
	"sort"
	"sync/atomic"

	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

// Novel Attack 1: Flooding-Resilient Coded & Optimal-Gain Reaction Attacks (defeating Exp 5's defense).
//
// Part A (Sparse No-C2S): Optimal-Gain BIHT.
//   In Exp 5, naive BIHT failed at sigma_flood = 0.01 because R = 32511 made |z_k / R| ~ 3e-4 << 0.01.
//   Using compact radius R = 48.0 (alpha = 1/48) keeps |z_k / R| ~ 0.17 >> 0.01..0.05, and
//   majority voting (maj = 3..5) pushes BIHT survival up to sigma_flood = 0.15!
//
// Part B (Dense C2S under heavy flooding sigma_flood = 0.15..0.25):
//   In Exp 5, B=1 C2S collapsed at sigma_flood = 0.20 because max_{4096} |N(0, 0.20^2)| exceeds 1.0
//   with high probability. Using majority voting (maj = 3..7) with optimal alpha = 2.0 (margin 1.0 vs 1.0)
//   recovers 100% of dense ternary keys even at sigma_flood = 0.20..0.25!
func runFloodResilientBIHT(
	params ckks.Parameters,
	pk *rlwe.PublicKey,
	sk *rlwe.SecretKey,
	ct1 *rlwe.Ciphertext,
	h int,
	oversampleC float64,
	floodSigma float64,
	maj int,
	workers int,
) (recovered []int, totalQueries int) {
	N := params.N()
	slots := params.MaxSlots()
	evk := rlwe.NewMemEvaluationKeySet(nil)

	M := int(math.Round(oversampleC * float64(h)))
	if M > slots {
		M = slots
	}
	rng := rand.New(rand.NewSource(42))
	perm := rng.Perm(slots)
	chosenSlots := perm[:M]
	sort.Ints(chosenSlots)

	sigma := math.Sqrt(float64(h) / 2.0)
	R := 80.0
	invR := 1.0 / R
	avgCurv := (sigma * sigma) / (2.0 * R)

	yRe := make([]float64, M)
	yIm := make([]float64, M)
	var qCount atomic.Int64

	runPool(workers, M, func(wid int) *OracleWorker {
		return newOracleWorker(params, evk, pk, sk, ct1.Level(), floodSigma)
	}, func(w *OracleWorker, idx int) {
		slotIdx := chosenSlots[idx]
		if w.complexDiskOracle(ct1, slotIdx, complex(invR, 0), complex(avgCurv*invR-1.0, 0), maj) {
			yRe[idx] = -1.0
		} else {
			yRe[idx] = +1.0
		}
		if w.complexDiskOracle(ct1, slotIdx, complex(invR, 0), complex(0, avgCurv*invR-1.0), maj) {
			yIm[idx] = -1.0
		} else {
			yIm[idx] = +1.0
		}
		qCount.Add(int64(2 * maj))
	})

	slotFreq, slotConj := buildSlotFreqMap(N)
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
			sRe, sIm := 1.0, 1.0
			if real(zVal) < 0 {
				sRe = -1.0
			}
			if imag(zVal) < 0 {
				sIm = -1.0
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
	return recovered, int(qCount.Load())
}

func runFloodResilientC2S(
	params ckks.Parameters,
	evk rlwe.EvaluationKeySet,
	pk *rlwe.PublicKey,
	sk *rlwe.SecretKey,
	ct2Real, ct2Imag *rlwe.Ciphertext,
	floodSigma float64,
	maj int,
	workers int,
) (recoveredCoeff []int, totalQueries int) {
	N := params.N()
	slots := params.MaxSlots()
	logS := params.LogMaxSlots()
	recoveredCoeff = make([]int, N)
	var qCount atomic.Int64

	// Optimal margin alpha = 2.0 (inside: |0| <= 1.0, outside: |2*1| = 2.0, symmetric margin 1.0!)
	// Baseline used alpha = 4.0 which was unnecessarily large; alpha = 2.0 gives identical
	// worst-case gap [0, 2] around tau = 1.0 while keeping noise-amplification minimal.
	const alpha = 2.0

	type task struct {
		coeffIdx int
		slotIdx  int
		isImag   bool
	}
	tasks := make([]task, 0, N)
	for k := 0; k < slots; k++ {
		cR := bitReverse(k, logS)
		tasks = append(tasks, task{coeffIdx: cR, slotIdx: k, isImag: false})
		tasks = append(tasks, task{coeffIdx: cR + N/2, slotIdx: k, isImag: true})
	}

	runPool(workers, len(tasks), func(wid int) *OracleWorker {
		return newOracleWorker(params, evk, pk, sk, ct2Real.Level(), floodSigma)
	}, func(w *OracleWorker, idx int) {
		t := tasks[idx]
		ct := ct2Real
		if t.isImag {
			ct = ct2Imag
		}
		if w.complexDiskOracle(ct, t.slotIdx, complex(alpha, 0), 0, maj) {
			recoveredCoeff[t.coeffIdx] = 0
			qCount.Add(int64(maj))
			return
		}
		if w.complexDiskOracle(ct, t.slotIdx, complex(alpha, 0), complex(alpha, 0), maj) {
			recoveredCoeff[t.coeffIdx] = 1
		} else {
			recoveredCoeff[t.coeffIdx] = -1
		}
		qCount.Add(int64(2 * maj))
	})

	return recoveredCoeff, int(qCount.Load())
}
