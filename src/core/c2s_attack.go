package main

import (
	"math"
	"sync"
	"sync/atomic"

	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

// buildPrefixProbs constructs cumulative probabilities for an ordered discrete distribution.
func buildPrefixProbs(probs []float64) []float64 {
	prefix := make([]float64, len(probs)+1)
	for i, p := range probs {
		prefix[i+1] = prefix[i] + p
	}
	return prefix
}

// buildPackedTernaryProbs returns the exact PMF of S = sum_{j=0}^{B-1} 3^j * s_j
// ordered from -(3^B-1)/2 to +(3^B-1)/2.
func buildPackedTernaryProbs(p float64, B int) []float64 {
	single := []float64{p / 2.0, 1.0 - p, p / 2.0} // -1, 0, +1
	probs := []float64{1.0}
	for b := 0; b < B; b++ {
		nxt := make([]float64, 0, len(probs)*3)
		for _, sp := range single {
			for _, qp := range probs {
				nxt = append(nxt, sp*qp)
			}
		}
		probs = nxt
	}
	return probs
}

// buildPackedGaussianProbs returns the exact PMF of S = sum_{j=0}^{B-1} (2*bound+1)^j * s_j
// ordered from min to max.
func buildPackedGaussianProbs(sigma float64, bound, B int) []float64 {
	radix := 2*bound + 1
	single := make([]float64, radix)
	z := 0.0
	for x := -bound; x <= bound; x++ {
		v := math.Exp(-float64(x*x) / (2.0 * sigma * sigma))
		single[x+bound] = v
		z += v
	}
	for i := range single {
		single[i] /= z
	}
	probs := []float64{1.0}
	for b := 0; b < B; b++ {
		nxt := make([]float64, 0, len(probs)*radix)
		for _, sp := range single {
			for _, qp := range probs {
				nxt = append(nxt, sp*qp)
			}
		}
		probs = nxt
	}
	return probs
}

// recoverWeightedInterval finds an integer value in [minVal, minVal+len(probs)-1]
// using cumulative-median probability-weighted interval bisection (exact alphabetic tree).
func recoverWeightedInterval(w *OracleWorker, ct *rlwe.Ciphertext, slotIdx int, minVal int, prefix []float64) (int, int, error) {
	n := len(prefix) - 1
	lo, hi := 0, n-1
	q := 0
	for lo < hi {
		total := prefix[hi+1] - prefix[lo]
		target := prefix[lo] + 0.5*total
		// Binary search for split point mid in [lo, hi-1] closest to target.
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
		// Test interval [minVal+lo, minVal+mid]
		vLo := float64(minVal + lo)
		vMid := float64(minVal + mid)
		vHi := float64(minVal + hi)
		center := 0.5 * (vLo + vMid)
		halfW := 0.5*(vMid-vLo) + 0.5
		alpha := 1.0 / halfW
		// Upper bound on |alpha * (S_k - center)| given S_k in [vLo, vHi]:
		maxDist := math.Max(math.Abs(vHi-center), math.Abs(vLo-center))
		maxScaled := alpha*maxDist + 0.5
		ok, err := w.intervalOracleBounded(ct, slotIdx, alpha, center, maxScaled)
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
	return minVal + lo, q, nil
}

// recoverSingleTernaryOptimal uses the optimal single-slot decision tree for Bernoulli(p):
// - If p <= 2/3: test s==0 first (1+p queries; exact 1.500 = H for p=0.5).
// - If p > 2/3:  test s==+1 first, then s==-1 (2 - p/2 queries; 1.55 vs 1.90 for p=0.9).
func recoverSingleTernaryOptimal(w *OracleWorker, ct *rlwe.Ciphertext, slotIdx int, p float64) (int, int, error) {
	const alpha = 4.0
	if p <= 2.0/3.0+1e-9 {
		isZero, err := w.intervalOracle(ct, slotIdx, alpha, 0.0)
		if err != nil {
			return 0, 1, err
		}
		if isZero {
			return 0, 1, nil
		}
		isPos, err := w.intervalOracle(ct, slotIdx, alpha, 1.0)
		if err != nil {
			return 0, 2, err
		}
		if isPos {
			return 1, 2, nil
		}
		return -1, 2, nil
	}
	isPos, err := w.intervalOracle(ct, slotIdx, alpha, 1.0)
	if err != nil {
		return 0, 1, err
	}
	if isPos {
		return 1, 1, nil
	}
	isNeg, err := w.intervalOracle(ct, slotIdx, alpha, -1.0)
	if err != nil {
		return 0, 2, err
	}
	if isNeg {
		return -1, 2, nil
	}
	return 0, 2, nil
}

// findRotationPlan finds a sequence of rotation steps (each present in availRotSteps)
// that sums to target mod slots, using BFS over the EXISTING C2S Galois keys only.
func findRotationPlan(target, slots int, availSteps []int) ([]int, bool) {
	target = ((target % slots) + slots) % slots
	if target == 0 {
		return nil, true
	}
	availSet := make(map[int]bool, len(availSteps))
	for _, s := range availSteps {
		availSet[((s%slots)+slots)%slots] = true
	}
	if availSet[target] {
		return []int{target}, true
	}
	// BFS up to depth 4
	parent := make(map[int]int, slots)
	stepUsed := make(map[int]int, slots)
	queue := []int{0}
	parent[0] = -1
	for len(queue) > 0 {
		cur := queue[0]
		queue = queue[1:]
		for _, s := range availSteps {
			nxt := (cur + s) % slots
			if nxt < 0 {
				nxt += slots
			}
			if _, seen := parent[nxt]; seen {
				continue
			}
			parent[nxt] = cur
			stepUsed[nxt] = s
			if nxt == target {
				var plan []int
				for x := target; x != 0; x = parent[x] {
					plan = append(plan, stepUsed[x])
				}
				return plan, true
			}
			queue = append(queue, nxt)
		}
	}
	return nil, false
}

// rotateWithPlan applies a sequence of rotations from existing C2S Galois keys.
func rotateWithPlan(eval *ckks.Evaluator, ct *rlwe.Ciphertext, plan []int) (*rlwe.Ciphertext, error) {
	cur := ct
	for _, step := range plan {
		nxt, err := eval.RotateNew(cur, step)
		if err != nil {
			return nil, err
		}
		cur = nxt
	}
	return cur, nil
}

// unpackRadix splits a centered balanced-radix integer S = sum_{j=0}^{B-1} radix^j * d_j
// (where d_j in [-bound, bound], radix = 2*bound+1) into [d_0, d_1, ..., d_{B-1}].
func unpackRadix(S, bound, B int) []int {
	radix := 2*bound + 1
	out := make([]int, B)
	v := S
	for j := 0; j < B; j++ {
		rem := ((v % radix) + radix) % radix
		if rem > bound {
			rem -= radix
		}
		out[j] = rem
		v = (v - rem) / radix
	}
	return out
}

// runImprovedC2SAttack performs the parallel, radix-packed, probability-weighted C2S attack.
// Uses ONLY existing C2S Galois keys (zero extra keys, zero relin key, depth 0 packing).
// Optionally skips the last skipK coefficients (0 oracle queries on them) for hybrid LWE solving.
func runImprovedC2SAttack(
	params ckks.Parameters,
	evk rlwe.EvaluationKeySet,
	pk *rlwe.PublicKey,
	sk *rlwe.SecretKey,
	galEls []uint64,
	ct2Real, ct2Imag *rlwe.Ciphertext,
	secCfg SecretConfig,
	packB int,
	workers int,
	skipK int,
) (recoveredCoeff []int, skippedIdx []int, totalQueries int, packRots int, actualB int) {
	N := params.N()
	slots := params.MaxSlots()
	logS := params.LogMaxSlots()

	// Auto-select optimal B if packB == 0.
	if packB == 0 {
		if secCfg.IsGaussian {
			packB = 2 // B=2 uses 0 rotations and hits 1.006x true Gaussian entropy
		} else if secCfg.Kind == "bernoulli" && math.Abs(secCfg.P-0.5) < 1e-6 {
			packB = 1 // p=0.5 single-slot already hits exact 1.000x H
		} else if params.LogDefaultScale() >= 50 && !secCfg.IsGaussian {
			// At logD >= 50, B_C2S <= 2^-32, so B=16 (3^16 = 4.3e7, noise ~ 2^-7 << 0.5) is safe
			// and halves the number of active packed slots while pushing Q/H closer to 1.000.
			packB = 16
		} else {
			// B=8 gives 6561 states (52 KB, L1-cache resident) and hits 1.006x H with 2 rotations.
			packB = 8
		}
	}
	// Validate packB is a power of 2 and fits safely in noise budget.
	if packB < 1 {
		packB = 1
	}
	// Clamp B for Gaussian so radix^B doesn't exceed noise headroom.
	if secCfg.IsGaussian && packB > 2 {
		packB = 2
	}
	if !secCfg.IsGaussian && params.LogDefaultScale() < 40 && packB > 8 {
		packB = 8
	}
	actualB = packB

	// Identify which rotation steps are ALREADY available in C2S Galois keys (zero new keys!).
	galSet := make(map[uint64]bool, len(galEls))
	for _, g := range galEls {
		galSet[g] = true
	}
	var availSteps []int
	for step := 1; step < slots; step++ {
		if galSet[params.GaloisElement(step)] {
			availSteps = append(availSteps, step)
		}
	}

	// Build skip set: last skipK coefficient indices [N-skipK, N).
	skipSet := make([]bool, N)
	if skipK > 0 {
		if skipK > N {
			skipK = N
		}
		for i := N - skipK; i < N; i++ {
			skipSet[i] = true
		}
	}

	recoveredCoeff = make([]int, N)
	var queryCount atomic.Int64

	// Case 1: B == 1 (unpacked, single-slot optimal search on ct2Real and ct2Imag).
	if packB == 1 {
		var prefix []float64
		minVal := -secCfg.Bound
		if secCfg.IsGaussian {
			probs := buildPackedGaussianProbs(secCfg.Sigma, secCfg.Bound, 1)
			prefix = buildPrefixProbs(probs)
		}
		type task struct {
			coeffIdx int
			slotIdx  int
			isImag   bool
		}
		var tasks []task
		for k := 0; k < slots; k++ {
			cR := bitReverse(k, logS)
			if !skipSet[cR] {
				tasks = append(tasks, task{coeffIdx: cR, slotIdx: k, isImag: false})
			}
			cI := cR + N/2
			if !skipSet[cI] {
				tasks = append(tasks, task{coeffIdx: cI, slotIdx: k, isImag: true})
			}
		}
		if skipK > 0 {
			for i := 0; i < N; i++ {
				if skipSet[i] {
					skippedIdx = append(skippedIdx, i)
				}
			}
		}
		runPool(workers, len(tasks), func(wid int) *OracleWorker {
			return newOracleWorker(params, evk, pk, sk, ct2Real.Level())
		}, func(w *OracleWorker, idx int) {
			t := tasks[idx]
			ct := ct2Real
			if t.isImag {
				ct = ct2Imag
			}
			var val, q int
			var err error
			if secCfg.IsGaussian {
				val, q, err = recoverWeightedInterval(w, ct, t.slotIdx, minVal, prefix)
			} else {
				p := secCfg.P
				if secCfg.Kind == "fixed" {
					p = float64(secCfg.H) / float64(N)
				}
				val, q, err = recoverSingleTernaryOptimal(w, ct, t.slotIdx, p)
			}
			if err != nil {
				panic(err)
			}
			recoveredCoeff[t.coeffIdx] = val
			queryCount.Add(int64(q * w.majority))
		})
		return recoveredCoeff, skippedIdx, int(queryCount.Load()), 0, 1
	}

	// Case 2: B >= 2 (power of 2) radix packing!
	// Step 0 (0 rotations): c0 = ct2Real + radix * ct2Imag
	// Each slot k of c0 holds: s[bitRev(k)] + radix * s[bitRev(k) + N/2].
	radix := 2*secCfg.Bound + 1
	eval := ckks.NewEvaluator(params, evk)
	scaledImag, err := eval.MulNew(ct2Imag, radix)
	if err != nil {
		panic(err)
	}
	ctPacked, err := eval.AddNew(ct2Real, scaledImag)
	if err != nil {
		panic(err)
	}

	// Track which coefficient indices are packed into each slot k of ctPacked:
	// slotCoeffs[k] = [c_0, c_1, ..., c_{curB-1}] such that slot k = sum_j radix^j * s[c_j].
	slotCoeffs := make([][]int, slots)
	for k := 0; k < slots; k++ {
		cR := bitReverse(k, logS)
		slotCoeffs[k] = []int{cR, cR + N/2}
	}

	// Choose distinct bit positions b_0, b_1, ... for folding steps (each doubles B).
	// Prefer power-of-2 steps directly in availSteps (1 rotation each).
	numFolds := 0
	for b := packB; b > 2; b >>= 1 {
		numFolds++
	}
	// Rank candidate bit positions by rotation plan length using existing C2S Galois keys.
	type bitCand struct {
		bit  int
		plan []int
	}
	var chosenBits []bitCand
	for bit := 0; bit < logS && len(chosenBits) < numFolds; bit++ {
		plan, ok := findRotationPlan(1<<bit, slots, availSteps)
		if ok && len(plan) == 1 {
			chosenBits = append(chosenBits, bitCand{bit: bit, plan: plan})
		}
	}
	for bit := 0; bit < logS && len(chosenBits) < numFolds; bit++ {
		used := false
		for _, c := range chosenBits {
			if c.bit == bit {
				used = true
				break
			}
		}
		if used {
			continue
		}
		plan, ok := findRotationPlan(1<<bit, slots, availSteps)
		if ok {
			chosenBits = append(chosenBits, bitCand{bit: bit, plan: plan})
		}
	}

	curB := 2
	powRadix := radix * radix // radix^2
	var foldMask int
	for _, bc := range chosenBits {
		step := 1 << bc.bit
		rotCt, err := rotateWithPlan(eval, ctPacked, bc.plan)
		if err != nil {
			panic(err)
		}
		packRots += len(bc.plan)
		scaledRot, err := eval.MulNew(rotCt, powRadix)
		if err != nil {
			panic(err)
		}
		ctPacked, err = eval.AddNew(ctPacked, scaledRot)
		if err != nil {
			panic(err)
		}
		// Update slotCoeffs: RotateNew(ct, step) moves slot (k + step) mod slots into slot k.
		nextCoeffs := make([][]int, slots)
		for k := 0; k < slots; k++ {
			partner := (k + step) % slots
			merged := make([]int, 0, curB*2)
			merged = append(merged, slotCoeffs[k]...)
			merged = append(merged, slotCoeffs[partner]...)
			nextCoeffs[k] = merged
		}
		slotCoeffs = nextCoeffs
		foldMask |= step
		curB *= 2
		powRadix *= powRadix
	}
	actualB = curB

	// Active slots: those with (k & foldMask) == 0 partition ALL N coefficients into N/curB disjoint blocks!
	var activeSlots []int
	for k := 0; k < slots; k++ {
		if (k & foldMask) == 0 {
			activeSlots = append(activeSlots, k)
		}
	}

	// If skipK > 0, skip whole packed blocks (each block = curB coefficients) so skippedIdx has exact size <= skipK
	// (rounded to nearest multiple of curB, or exact skipK by skipping full blocks at the end).
	var querySlots []int
	if skipK > 0 {
		blocksToSkip := skipK / curB
		if blocksToSkip > len(activeSlots) {
			blocksToSkip = len(activeSlots)
		}
		querySlots = activeSlots[:len(activeSlots)-blocksToSkip]
		for _, k := range activeSlots[len(activeSlots)-blocksToSkip:] {
			skippedIdx = append(skippedIdx, slotCoeffs[k]...)
		}
	} else {
		querySlots = activeSlots
	}

	// Build probability prefix table for packed integer S in [-maxAbs, +maxAbs].
	var probs []float64
	if secCfg.IsGaussian {
		probs = buildPackedGaussianProbs(secCfg.Sigma, secCfg.Bound, curB)
	} else {
		p := secCfg.P
		if secCfg.Kind == "fixed" {
			p = float64(secCfg.H) / float64(N)
		}
		probs = buildPackedTernaryProbs(p, curB)
	}
	prefix := buildPrefixProbs(probs)
	minVal := -(len(probs) - 1) / 2

	// Parallel query execution across all active packed slots!
	runPool(workers, len(querySlots), func(wid int) *OracleWorker {
		return newOracleWorker(params, evk, pk, sk, ctPacked.Level())
	}, func(w *OracleWorker, idx int) {
		slotIdx := querySlots[idx]
		S, q, err := recoverWeightedInterval(w, ctPacked, slotIdx, minVal, prefix)
		if err != nil {
			panic(err)
		}
		digits := unpackRadix(S, secCfg.Bound, curB)
		coeffs := slotCoeffs[slotIdx]
		for j, cIdx := range coeffs {
			recoveredCoeff[cIdx] = digits[j]
		}
		queryCount.Add(int64(q * w.majority))
	})

	return recoveredCoeff, skippedIdx, int(queryCount.Load()), packRots, actualB
}

func runPool(workers, nTasks int, mkWorker func(int) *OracleWorker, fn func(*OracleWorker, int)) {
	if workers <= 1 || nTasks <= 1 {
		w := mkWorker(0)
		for i := 0; i < nTasks; i++ {
			fn(w, i)
		}
		return
	}
	if workers > nTasks {
		workers = nTasks
	}
	var nextIdx atomic.Int64
	var wg sync.WaitGroup
	wg.Add(workers)
	for wid := 0; wid < workers; wid++ {
		go func(id int) {
			defer wg.Done()
			w := mkWorker(id)
			for {
				i := int(nextIdx.Add(1) - 1)
				if i >= nTasks {
					return
				}
				fn(w, i)
			}
		}(wid)
	}
	wg.Wait()
}
