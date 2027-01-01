// Upgraded CKKS reaction attack suite in Lattigo v6.2.0:
//   -mode=c2s       : Parallel, zero-alloc, radix-packed & probability-weighted C2S attack (+ optional -skip-k hybrid LWE)
//   -mode=grouptest : Unified Real+i*Imag Hwang Generalized Binary Splitting (GBSA) + multi-limb LWE export
//   -mode=noc2s     : Direct Fourier attack with ZERO Galois keys, ZERO bootstrapping, Level-1 leveled CKKS only
package main

import (
	"flag"
	"fmt"
	"math"
	"runtime"
	"time"

	"github.com/tuneinsight/lattigo/v6/circuits/ckks/dft"
	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

func main() {
	mode := flag.String("mode", "c2s", "attack mode: c2s | grouptest | noc2s")
	logN := flag.Int("logn", 12, "log2 of ring dimension")
	logD := flag.Int("logd", 30, "log2 of CKKS scale Delta")
	logQ0 := flag.Int("logq0", 35, "log2 of level-0 modulus q_0")
	secretSpec := flag.String("secret", "p:0.666667", "secret distribution: p:<float>, h:<int>, g[:<sigma>]")
	packB := flag.Int("pack", 0, "radix packing block size (0=auto, 1=unpacked, 2, 4, 8, 16)")
	workers := flag.Int("workers", runtime.NumCPU(), "number of parallel worker goroutines")
	skipK := flag.Int("skip-k", 0, "hybrid mode: skip K coordinates and export reduced multi-limb LWE instance")
	knownH := flag.Bool("known-h", true, "grouptest: use exact Hwang GBSA with known h (false = adaptive unknown h)")
	noc2sW := flag.Float64("noc2s-w", 0.45, "noc2s: quantization step width as fraction of DFT sigma")
	noc2sDR := flag.Bool("noc2s-dr", false, "noc2s: enable Douglas-Rachford box projection")
	bihtC := flag.Float64("biht-c", 0, "noc2s sparse BIHT: oversampling factor M = c*h (0 = default)")
	oracleFlip := flag.Float64("oracle-flip", 0, "flip 1-bit oracle output with probability eps")
	majority := flag.Int("majority", 1, "repeat each oracle query K times (majority vote)")
	floodSigma := flag.Float64("flood-sigma", 0, "add Gaussian decryption flooding noise N(0, sigma^2) per slot")
	trials := flag.Int("trials", 1, "number of independent trials to run and aggregate")
	exportPath := flag.String("export", "", "path to export reduced multi-limb LWE instance (for solve_lwe.py)")
	measureC2S := flag.Bool("c2s-noise", false, "measure empirical B_C2S noise after C2S")
	flag.Parse()

	globalOracleFlip = *oracleFlip
	globalMajority = *majority
	globalFloodSigma = *floodSigma

	secCfg := parseSecret(*secretSpec)
	psize := 50
	if *logD > 50 {
		psize = *logD
	}

	var logQ []int
	if *mode == "noc2s" {
		// Leveled CKKS ONLY: 2 primes (level 1), ZERO C2S primes, ZERO Galois keys!
		logQ = []int{*logQ0, psize}
	} else {
		// Exact same 6-prime chain as baseline paper parameters.
		logQ = []int{*logQ0, psize, psize, psize, psize, psize}
	}

	params, err := ckks.NewParametersFromLiteral(ckks.ParametersLiteral{
		LogN:            *logN,
		LogQ:            logQ,
		LogP:            []int{61, 61},
		LogDefaultScale: *logD,
		Xs:              secCfg.Dist,
	})
	if err != nil {
		panic(err)
	}
	N := 1 << params.LogN()
	ringQ := params.RingQ()
	delta := uint64(1) << *logD

	fmt.Printf("=== Improved CKKS Reaction Attack (mode=%s) ===\n", *mode)
	fmt.Printf("logN=%d  logQ0=%d  logDelta=%d  logQ_total=%.1f  levels=%d  secret=%s  workers=%d\n",
		*logN, *logQ0, *logD, params.LogQ(), params.MaxLevel()+1, secCfg.Label, *workers)

	kgen := rlwe.NewKeyGenerator(params)
	var c2sMatrices dft.Matrix
	var galEls []uint64
	encoder := ckks.NewEncoder(params)
	if *mode != "noc2s" {
		logSlots := params.LogMaxSlots()
		c2sLit := dft.MatrixLiteral{
			Type:     dft.HomomorphicEncode,
			Format:   dft.RepackImagAsReal,
			LogSlots: logSlots,
			LevelQ:   params.MaxLevelQ(),
			LevelP:   params.MaxLevelP(),
			Levels:   []int{1, 1, 1, 1},
		}
		c2sMatrices, err = dft.NewMatrixFromLiteral(params, c2sLit, encoder)
		if err != nil {
			panic(fmt.Errorf("NewMatrixFromLiteral: %w", err))
		}
		galEls = append(c2sLit.GaloisElements(params), params.GaloisElementOrderTwoOrthogonalSubgroup())
	}

	var qStats, wStats []float64
	exactTrials := 0

	for trial := 0; trial < *trials; trial++ {
		sk, pk := kgen.GenKeyPairNew()
		dec := rlwe.NewDecryptor(params, sk)
		secret := extractSecret(sk, ringQ, N)
		hw := 0
		for _, v := range secret {
			if v != 0 {
				hw++
			}
		}
		if *trials == 1 {
			fmt.Printf("Secret hamming weight = %d / %d\n", hw, N)
		}

		ct1 := buildShiftedCt(params, pk, delta)
		if *trials == 1 {
			verifyShiftedCt(params, dec, ct1, secret, delta)
		}

		if *mode == "noc2s" {
			if *trials == 1 {
				fmt.Printf("Galois keys: 0  Relinearization key: false  C2S: NONE\n")
			}
			tAttack := time.Now()
			var recovered []int
			var queries int
			var maxErr float64
			var uncertain []int
			if secCfg.Kind == "fixed" && secCfg.H <= N/16 {
				recovered, queries = runNoC2SSparseBIHT(params, pk, sk, ct1, secCfg.H, *bihtC, *workers, secret)
			} else {
				recovered, queries, maxErr, uncertain = runNoC2SFourierAttack(
					params, pk, sk, ct1, secCfg, *noc2sW, *noc2sDR, *workers, *skipK, *exportPath, secret,
				)
			}
			wall := time.Since(tAttack)
			correct := 0
			wrongOutsideUnc := 0
			uncSet := make(map[int]bool, len(uncertain))
			for _, u := range uncertain {
				uncSet[u] = true
			}
			for i := 0; i < N; i++ {
				if recovered[i] == secret[i] {
					correct++
				} else if !uncSet[i] {
					wrongOutsideUnc++
				}
			}
			if wrongOutsideUnc == 0 {
				exactTrials++
			}
			qStats = append(qStats, float64(queries))
			wStats = append(wStats, wall.Seconds())
			fmt.Printf("SUMMARY trial=%d mode=noc2s secret=%s logn=%d logq0=%d logd=%d N=%d hw=%d correct=%d queries=%d ratio=%.4f max_coeff_err=%.3f galois_keys=0 no_rlk=true skip_k=%d wrong_outside_skip=%d flip=%.4f maj=%d flood=%.4f wall_seconds=%.4f\n",
				trial+1, secCfg.Label, *logN, *logQ0, *logD, N, hw, correct, queries, float64(queries)/float64(N), maxErr, len(uncertain), wrongOutsideUnc, *oracleFlip, *majority, *floodSigma, wall.Seconds())
			continue
		}

		galKeys := kgen.GenGaloisKeysNew(galEls, sk)
		evk := rlwe.NewMemEvaluationKeySet(nil, galKeys...)
		eval := ckks.NewEvaluator(params, evk)
		dftEval := dft.NewEvaluator(params, eval)

		tC2S := time.Now()
		ct2Real, ct2Imag, err := dftEval.CoeffsToSlotsNew(ct1, c2sMatrices)
		if err != nil {
			panic(fmt.Errorf("CoeffsToSlots: %w", err))
		}
		if *trials == 1 {
			fmt.Printf("C2S done in %.2fs  ctReal.Level=%d ctImag.Level=%d  scale=2^%.2f  galois_keys=%d  no_rlk=true\n",
				time.Since(tC2S).Seconds(), ct2Real.Level(), levelOf(ct2Imag), math.Log2(ct2Real.Scale.Float64()), len(galEls))
		}
		if *measureC2S && *trials == 1 {
			measureC2SNoise(params, encoder, dec, ct2Real, ct2Imag, secret)
		}

		switch *mode {
		case "grouptest":
			tAttack := time.Now()
			kh := 0
			if *knownH {
				if secCfg.Kind == "fixed" {
					kh = secCfg.H
				} else {
					kh = hw
				}
			}
			_, queries, fp, fn := runUnifiedHwangGroupTest(params, evk, pk, sk, ct2Real, ct2Imag, secret, kh, *exportPath)
			wall := time.Since(tAttack)
			if fp == 0 && fn == 0 {
				exactTrials++
			}
			qStats = append(qStats, float64(queries))
			wStats = append(wStats, wall.Seconds())
			fmt.Printf("SUMMARY trial=%d mode=grouptest secret=%s logn=%d logq0=%d logd=%d N=%d hw=%d exact_support=%t fp=%d fn=%d queries=%d ratio=%.4f known_h=%t flip=%.4f maj=%d flood=%.4f no_rlk=true wall_seconds=%.4f\n",
				trial+1, secCfg.Label, *logN, *logQ0, *logD, N, hw, fp == 0 && fn == 0, fp, fn, queries, float64(queries)/float64(N), *knownH, *oracleFlip, *majority, *floodSigma, wall.Seconds())

		case "c2s":
			tAttack := time.Now()
			recovered, skippedIdx, queries, packRots, actualB := runImprovedC2SAttack(
				params, evk, pk, sk, galEls, ct2Real, ct2Imag, secCfg, *packB, *workers, *skipK,
			)
			wall := time.Since(tAttack)

			skipSet := make(map[int]bool, len(skippedIdx))
			for _, idx := range skippedIdx {
				skipSet[idx] = true
			}
			queriedCorrect := 0
			queriedTotal := N - len(skippedIdx)
			for i := 0; i < N; i++ {
				if !skipSet[i] && recovered[i] == secret[i] {
					queriedCorrect++
				}
			}
			if queriedCorrect == queriedTotal {
				exactTrials++
			}
			qStats = append(qStats, float64(queries))
			wStats = append(wStats, wall.Seconds())
			if len(skippedIdx) > 0 && *exportPath != "" {
				if err := exportMultiLimbLWE(params, pk, skippedIdx, recovered, secret, "ternary", *exportPath); err != nil {
					panic(err)
				}
			}
			fmt.Printf("SUMMARY trial=%d mode=c2s secret=%s logn=%d logq0=%d logd=%d N=%d hw=%d pack_B=%d pack_rots=%d queried=%d correct=%d skipped=%d queries=%d ratio=%.4f flip=%.4f maj=%d flood=%.4f no_rlk=true wall_seconds=%.4f\n",
				trial+1, secCfg.Label, *logN, *logQ0, *logD, N, hw, actualB, packRots, queriedTotal, queriedCorrect, len(skippedIdx), queries, float64(queries)/float64(N), *oracleFlip, *majority, *floodSigma, wall.Seconds())

		default:
			panic(fmt.Errorf("unknown -mode %q", *mode))
		}
	}

	if *trials > 1 {
		meanSD := func(xs []float64) (float64, float64) {
			sum := 0.0
			for _, x := range xs {
				sum += x
			}
			mu := sum / float64(len(xs))
			v := 0.0
			for _, x := range xs {
				d := x - mu
				v += d * d
			}
			sd := 0.0
			if len(xs) > 1 {
				sd = math.Sqrt(v / float64(len(xs)-1))
			}
			return mu, sd
		}
		qMu, qSd := meanSD(qStats)
		wMu, wSd := meanSD(wStats)
		fmt.Printf("STATS mode=%s secret=%s logn=%d N=%d trials=%d exact=%d/%d queries_mean=%.2f queries_std=%.2f wall_mean=%.4f wall_std=%.4f flip=%.4f maj=%d flood=%.4f\n",
			*mode, secCfg.Label, *logN, N, *trials, exactTrials, *trials, qMu, qSd, wMu, wSd, *oracleFlip, *majority, *floodSigma)
	}
}
