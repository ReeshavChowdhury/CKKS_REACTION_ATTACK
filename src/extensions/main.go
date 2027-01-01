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
	attack := flag.String("attack", "flood_biht", "novel attack: flood_biht | flood_c2s | active_biht | evk | threshold")
	logN := flag.Int("logn", 12, "log2 of ring dimension")
	logD := flag.Int("logd", 30, "log2 of CKKS scale Delta")
	logQ0 := flag.Int("logq0", 35, "log2 of level-0 modulus q_0")
	secretSpec := flag.String("secret", "h:128", "secret distribution: p:<float> or h:<int>")
	oversampleC := flag.Float64("c", 8.0, "BIHT oversampling factor M = c*h")
	floodSigma := flag.Float64("flood", 0.05, "flooding/smudging noise std dev")
	maj := flag.Int("maj", 1, "majority vote repetitions per query")
	parties := flag.Int("parties", 3, "threshold CKKS number of parties")
	trials := flag.Int("trials", 10, "number of trials")
	workers := flag.Int("workers", runtime.NumCPU(), "parallel workers")
	flag.Parse()

	secCfg := parseSecret(*secretSpec)
	N := 1 << *logN

	var qStats, wStats []float64
	exactCount := 0

	{
		var logQ []int
		needC2S := (*attack == "flood_c2s" || *attack == "evk")
		if needC2S {
			logQ = []int{*logQ0, 50, 50, 50, 50, 50}
		} else {
			logQ = []int{*logQ0, 50}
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
		ringQ := params.RingQ()
		delta := uint64(1) << *logD
		kgen := rlwe.NewKeyGenerator(params)

		var c2sMatrices dft.Matrix
		var galEls []uint64
		if needC2S {
			c2sLit := dft.MatrixLiteral{
				Type:     dft.HomomorphicEncode,
				Format:   dft.RepackImagAsReal,
				LogSlots: params.LogMaxSlots(),
				LevelQ:   params.MaxLevelQ(),
				LevelP:   params.MaxLevelP(),
				Levels:   []int{1, 1, 1, 1},
			}
			enc := ckks.NewEncoder(params)
			c2sMatrices, err = dft.NewMatrixFromLiteral(params, c2sLit, enc)
			if err != nil {
				panic(err)
			}
			galEls = append(c2sLit.GaloisElements(params), params.GaloisElementOrderTwoOrthogonalSubgroup())
		}

		for t := 0; t < *trials; t++ {
			sk, pk := kgen.GenKeyPairNew()
			secret := extractSecret(sk, ringQ, N)
			t0 := time.Now()
			var rec []int
			var queries int
			var target []int = secret

			switch *attack {
			case "flood_biht":
				ct1 := buildShiftedCt(params, pk, delta)
				rec, queries = runFloodResilientBIHT(params, pk, sk, ct1, secCfg.H, *oversampleC, *floodSigma, *maj, *workers)

			case "active_biht":
				ct1 := buildShiftedCt(params, pk, delta)
				rec, queries = runActiveBIHT(params, pk, sk, ct1, secCfg.H, *oversampleC, *workers)

			case "flood_c2s":
				ct1 := buildShiftedCt(params, pk, delta)
				galKeys := kgen.GenGaloisKeysNew(galEls, sk)
				evk := rlwe.NewMemEvaluationKeySet(nil, galKeys...)
				dftEval := dft.NewEvaluator(params, ckks.NewEvaluator(params, evk))
				ct2R, ct2I, err := dftEval.CoeffsToSlotsNew(ct1, c2sMatrices)
				if err != nil {
					panic(err)
				}
				rec, queries = runFloodResilientC2S(params, evk, pk, sk, ct2R, ct2I, *floodSigma, *maj, *workers)

			case "evk":
				galKeys := kgen.GenGaloisKeysNew(galEls, sk)
				evk := rlwe.NewMemEvaluationKeySet(nil, galKeys...)
				rec, queries = runZeroPKEvkAttack(params, sk, c2sMatrices, evk, *workers)

			case "threshold":
				// Generate P additive party shares sk_0..sk_{P-1}; sk_global = sum sk_p.
				shares := make([]*rlwe.SecretKey, *parties)
				skGlobal := rlwe.NewSecretKey(params)
				for p := 0; p < *parties; p++ {
					shares[p] = kgen.GenSecretKeyNew()
					ringQ.Add(skGlobal.Value.Q, shares[p].Value.Q, skGlobal.Value.Q)
				}
				pkGlobal := kgen.GenPublicKeyNew(skGlobal)
				target = extractSecret(shares[0], ringQ, N)
				rec, queries = runThresholdShareAttack(params, pkGlobal, shares[0], *floodSigma, *maj, *workers)

			default:
				panic(fmt.Errorf("unknown -attack %q", *attack))
			}

			wall := time.Since(t0).Seconds()
			correct := 0
			for i := 0; i < N; i++ {
				if rec[i] == target[i] {
					correct++
				}
			}
			if correct == N {
				exactCount++
			}
			qStats = append(qStats, float64(queries))
			wStats = append(wStats, wall)
		}
	}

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
	fmt.Printf("NOVEL_STATS attack=%s secret=%s logn=%d N=%d trials=%d exact=%d/%d queries_mean=%.2f queries_std=%.2f wall_mean=%.4f wall_std=%.4f c=%.1f flood=%.4f maj=%d\n",
		*attack, secCfg.Label, *logN, N, *trials, exactCount, *trials, qMu, qSd, wMu, wSd, *oversampleC, *floodSigma, *maj)
}
