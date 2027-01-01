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

// Novel Attack 2: Two-Stage Active-Learning BIHT (0 Galois Keys, 2-Prime Leveled CKKS).
//
// Stage 1: Measure M1 = floor(0.6 * M) random Fourier slots at t = 0 and run 100 BIHT steps
//          to obtain an initial sparse estimate x_hat.
// Stage 2: Score all remaining unmeasured slots by uncertainty |Re(F x_hat)_k| + |Im(F x_hat)_k|
//          (smallest magnitude = closest to the 1-bit hyperplane boundary, maximizing mutual
//          information), query the top M2 = M - M1 most uncertain slots, and run 150 more BIHT steps!
func runActiveBIHT(
	params ckks.Parameters,
	pk *rlwe.PublicKey,
	sk *rlwe.SecretKey,
	ct1 *rlwe.Ciphertext,
	h int,
	oversampleC float64,
	workers int,
) (recovered []int, totalQueries int) {
	N := params.N()
	slots := params.MaxSlots()
	evk := rlwe.NewMemEvaluationKeySet(nil)

	M := int(math.Round(oversampleC * float64(h)))
	if M > slots {
		M = slots
	}
	M1 := int(math.Round(0.55 * float64(M)))
	M2 := M - M1

	rng := rand.New(rand.NewSource(42))
	perm := rng.Perm(slots)
	stage1Slots := perm[:M1]
	remainingSlots := perm[M1:]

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

	yRe := make([]float64, slots)
	yIm := make([]float64, slots)
	measured := make([]int, 0, M)
	var qCount atomic.Int64

	queryBatch := func(batch []int) {
		runPool(workers, len(batch), func(wid int) *OracleWorker {
			return newOracleWorker(params, evk, pk, sk, ct1.Level(), 0)
		}, func(w *OracleWorker, idx int) {
			slotIdx := batch[idx]
			if w.complexDiskOracle(ct1, slotIdx, complex(invR, 0), complex(avgCurv*invR-1.0, 0), 1) {
				yRe[slotIdx] = -1.0
			} else {
				yRe[slotIdx] = +1.0
			}
			if w.complexDiskOracle(ct1, slotIdx, complex(invR, 0), complex(0, avgCurv*invR-1.0), 1) {
				yIm[slotIdx] = -1.0
			} else {
				yIm[slotIdx] = +1.0
			}
			qCount.Add(2)
		})
	}

	// Stage 1: passive random slots
	queryBatch(stage1Slots)
	measured = append(measured, stage1Slots...)

	slotFreq, slotConj := buildSlotFreqMap(N)
	x := make([]float64, N)
	gradZ := make([]complex128, slots)
	type idxVal struct {
		idx int
		abs float64
	}
	ranked := make([]idxVal, N)
	const step = 0.05

	runBIHT := func(iters int) {
		for it := 0; it < iters; it++ {
			zx := negacyclicDFT(x)
			for i := range gradZ {
				gradZ[i] = 0
			}
			for _, slotIdx := range measured {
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
				res := complex(yRe[slotIdx]-sRe, yIm[slotIdx]-sIm)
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
	}

	runBIHT(100)

	// Stage 2: active selection of the M2 most uncertain unmeasured slots (smallest |F x_hat|)
	if M2 > 0 && len(remainingSlots) > 0 {
		zx := negacyclicDFT(x)
		type slotScore struct {
			slot int
			mag  float64
		}
		scores := make([]slotScore, len(remainingSlots))
		for i, sIdx := range remainingSlots {
			f := slotFreq[sIdx]
			zVal := zx[f]
			// Closest to EITHER Re=0 or Im=0 hyperplane -> highest information gain!
			scores[i] = slotScore{
				slot: sIdx,
				mag:  math.Min(math.Abs(real(zVal)), math.Abs(imag(zVal))),
			}
		}
		sort.Slice(scores, func(i, j int) bool { return scores[i].mag < scores[j].mag })
		take := M2
		if take > len(scores) {
			take = len(scores)
		}
		stage2Slots := make([]int, take)
		for i := 0; i < take; i++ {
			stage2Slots[i] = scores[i].slot
		}
		queryBatch(stage2Slots)
		measured = append(measured, stage2Slots...)
		runBIHT(150)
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
