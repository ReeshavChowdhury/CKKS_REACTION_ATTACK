package main

import (
	"fmt"
	"math"
	"sort"

	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

// universeItem represents one coordinate in the unified N-element universe
// spanning BOTH ct2Real (isImag=false) and ct2Imag (isImag=true).
type universeItem struct {
	slotIdx  int
	isImag   bool
	coeffIdx int
}

// runUnifiedHwangGroupTest recovers the exact support of a sparse secret over the unified
// N-element universe (Real + i*Imag in a single query, zero rotations) using Hwang's
// Generalized Binary Splitting Algorithm (GBSA) — either with known h or adaptive unknown h.
func runUnifiedHwangGroupTest(
	params ckks.Parameters,
	evk rlwe.EvaluationKeySet,
	pk *rlwe.PublicKey,
	sk *rlwe.SecretKey,
	ct2Real, ct2Imag *rlwe.Ciphertext,
	secret []int,
	knownH int, // > 0 for exact Hwang GBSA; <= 0 for adaptive unknown-h GBSA
	exportPath string,
) (support []int, queries int, fp int, fn int) {
	N := params.N()
	slots := params.MaxSlots()
	logS := params.LogMaxSlots()
	const alpha = 4.0

	// Build unified N-element universe ordered cleanly across both ciphertexts.
	items := make([]universeItem, 0, N)
	for k := 0; k < slots; k++ {
		items = append(items, universeItem{slotIdx: k, isImag: false, coeffIdx: bitReverse(k, logS)})
	}
	for k := 0; k < slots; k++ {
		items = append(items, universeItem{slotIdx: k, isImag: true, coeffIdx: bitReverse(k, logS) + N/2})
	}

	w := newOracleWorker(params, evk, pk, sk, ct2Real.Level())
	slotsR := make([]int, 0, slots)
	slotsI := make([]int, 0, slots)

	testSubset := func(sub []universeItem) bool {
		queries += w.majority
		slotsR = slotsR[:0]
		slotsI = slotsI[:0]
		for _, it := range sub {
			if it.isImag {
				slotsI = append(slotsI, it.slotIdx)
			} else {
				slotsR = append(slotsR, it.slotIdx)
			}
		}
		hasDef, err := w.unifiedSubsetOracle(ct2Real, ct2Imag, slotsR, slotsI, alpha)
		if err != nil {
			panic(err)
		}
		return hasDef
	}

	var found []int
	idx := 0

	if knownH > 0 {
		// Exact Hwang (1972) Generalized Binary Splitting Algorithm.
		d := knownH
		for idx < N && d > 0 {
			n := N - idx
			if n <= 2*d-2 {
				if testSubset(items[idx : idx+1]) {
					found = append(found, items[idx].coeffIdx)
					d--
				}
				idx++
				continue
			}
			l := n - d + 1
			a := int(math.Floor(math.Log2(float64(l) / float64(d))))
			if a < 0 {
				a = 0
			}
			gsize := 1 << a
			if gsize > n {
				gsize = n
			}
			group := items[idx : idx+gsize]
			if !testSubset(group) {
				idx += gsize
				continue
			}
			// Binary search for the FIRST defective in group (exact a queries).
			lo, hi := 0, gsize-1
			for lo < hi {
				mid := lo + (hi-lo)/2
				if testSubset(group[lo : mid+1]) {
					hi = mid
				} else {
					lo = mid + 1
				}
			}
			found = append(found, group[lo].coeffIdx)
			d--
			idx += lo + 1
		}
	} else {
		// Adaptive GBSA without knowing h a priori.
		for idx < N {
			n := N - idx
			if len(found) == 0 {
				g := 1
				for idx+g < N && !testSubset(items[idx:idx+g]) {
					idx += g
					g *= 2
				}
				if idx >= N {
					break
				}
				var group []universeItem
				if idx+g >= N {
					rem := items[idx:N]
					if !testSubset(rem) {
						break
					}
					group = rem
				} else {
					group = items[idx : idx+g]
				}
				lo, hi := 0, len(group)-1
				for lo < hi {
					mid := lo + (hi-lo)/2
					if testSubset(group[lo : mid+1]) {
						hi = mid
					} else {
						lo = mid + 1
					}
				}
				found = append(found, group[lo].coeffIdx)
				idx += lo + 1
				continue
			}
			estD := math.Max(1.0, float64(len(found))*float64(n)/float64(idx))
			if float64(n) <= 2.0*estD-2.0 {
				if testSubset(items[idx : idx+1]) {
					found = append(found, items[idx].coeffIdx)
				}
				idx++
				continue
			}
			a := int(math.Floor(math.Log2(math.Max(1.0, (float64(n)-estD+1.0)/estD))))
			if a < 0 {
				a = 0
			}
			gsize := 1 << a
			if gsize > n {
				gsize = n
			}
			group := items[idx : idx+gsize]
			if !testSubset(group) {
				idx += gsize
				continue
			}
			lo, hi := 0, gsize-1
			for lo < hi {
				mid := lo + (hi-lo)/2
				if testSubset(group[lo : mid+1]) {
					hi = mid
				} else {
					lo = mid + 1
				}
			}
			found = append(found, group[lo].coeffIdx)
			idx += lo + 1
		}
	}

	sort.Ints(found)
	recSet := make(map[int]bool, len(found))
	for _, c := range found {
		recSet[c] = true
	}
	trueSet := make(map[int]bool)
	for i, v := range secret {
		if v != 0 {
			trueSet[i] = true
		}
	}
	for c := range recSet {
		if !trueSet[c] {
			fp++
		}
	}
	for c := range trueSet {
		if !recSet[c] {
			fn++
		}
	}

	hTrue := len(trueSet)
	modeStr := "hwang-known-h"
	if knownH <= 0 {
		modeStr = "hwang-adaptive"
	}
	fmt.Printf("IMPROVED_GROUPTEST mode=%s N=%d h=%d queries=%d queries_per_h=%.2f exact_support=%v fp=%d fn=%d\n",
		modeStr, N, hTrue, queries, float64(queries)/math.Max(1, float64(hTrue)), fp == 0 && fn == 0, fp, fn)

	if exportPath != "" && fp == 0 && fn == 0 {
		knownZero := make([]int, N) // all coordinates outside support are 0
		if err := exportMultiLimbLWE(params, pk, found, knownZero, secret, "sign", exportPath); err != nil {
			panic(err)
		}
	}
	return found, queries, fp, fn
}
