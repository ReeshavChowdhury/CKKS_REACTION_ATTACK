package main

import (
	"bufio"
	"flag"
	"fmt"
	"math/rand"
	"os"
	"path/filepath"
	"sort"

	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/ring"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

func main() {
	logN := flag.Int("logn", 14, "log2 N")
	logQ0 := flag.Int("logq0", 45, "log2 q0")
	logD := flag.Int("logd", 40, "log2 Delta")
	k := flag.Int("k", 192, "unknown coordinates")
	mode := flag.String("mode", "ternary", "ternary (p:2/3) or sign (h:k)")
	trials := flag.Int("trials", 20, "number of instances")
	outDir := flag.String("outdir", ".", "output directory")
	prefix := flag.String("prefix", "lwe", "file prefix")
	seed := flag.Int64("seed", 1, "rng seed")
	flag.Parse()

	if err := os.MkdirAll(*outDir, 0755); err != nil {
		panic(err)
	}

	var dist ring.DistributionParameters
	if *mode == "sign" {
		dist = ring.Ternary{H: *k}
	} else {
		dist = ring.Ternary{P: 2.0 / 3.0}
	}

	params, err := ckks.NewParametersFromLiteral(ckks.ParametersLiteral{
		LogN:            *logN,
		LogQ:            []int{*logQ0, 50, 50, 50, 50, 50},
		LogP:            []int{61, 61},
		LogDefaultScale: *logD,
		Xs:              dist,
	})
	if err != nil {
		panic(err)
	}

	N := params.N()
	ringQ := params.RingQ()
	numLimbs := params.MaxLevel() + 1
	q0 := ringQ.SubRings[0].Modulus
	kgen := rlwe.NewKeyGenerator(params)
	rng := rand.New(rand.NewSource(*seed))

	for t := 0; t < *trials; t++ {
		sk, pk := kgen.GenKeyPairNew()
		cp := sk.Value.Q.CopyNew()
		ringQ.INTT(*cp, *cp)
		ringQ.IMForm(*cp, *cp)
		trueSecret := make([]int, N)
		for i := 0; i < N; i++ {
			x := cp.Coeffs[0][i]
			switch {
			case x == 0:
				trueSecret[i] = 0
			case x == 1:
				trueSecret[i] = 1
			case x == q0-1:
				trueSecret[i] = -1
			}
		}

		var unknownIdx []int
		if *mode == "sign" {
			for i := 0; i < N; i++ {
				if trueSecret[i] != 0 {
					unknownIdx = append(unknownIdx, i)
				}
			}
		} else {
			perm := rng.Perm(N)
			unknownIdx = append(unknownIdx, perm[:*k]...)
			sort.Ints(unknownIdx)
		}

		unknownMap := make(map[int]bool, len(unknownIdx))
		for _, idx := range unknownIdx {
			unknownMap[idx] = true
		}

		sKnown := ringQ.NewPoly()
		for i := 0; i < N; i++ {
			if unknownMap[i] || trueSecret[i] == 0 {
				continue
			}
			for l := 0; l < numLimbs; l++ {
				q := ringQ.SubRings[l].Modulus
				if trueSecret[i] > 0 {
					sKnown.Coeffs[l][i] = uint64(trueSecret[i])
				} else {
					sKnown.Coeffs[l][i] = q - uint64(-trueSecret[i])
				}
			}
		}
		ringQ.NTT(sKnown, sKnown)
		ringQ.MForm(sKnown, sKnown)

		aCp := pk.Value[1].Q.CopyNew()
		ringQ.INTT(*aCp, *aCp)
		ringQ.IMForm(*aCp, *aCp)

		prod := ringQ.NewPoly()
		ringQ.MulCoeffsMontgomery(pk.Value[1].Q, sKnown, prod)
		bRem := ringQ.NewPoly()
		ringQ.Add(pk.Value[0].Q, prod, bRem)
		ringQ.INTT(bRem, bRem)
		ringQ.IMForm(bRem, bRem)

		outPath := filepath.Join(*outDir, fmt.Sprintf("%s_t%03d.txt", *prefix, t))
		f, err := os.Create(outPath)
		if err != nil {
			panic(err)
		}
		w := bufio.NewWriter(f)
		fmt.Fprintf(w, "mode %s\n", *mode)
		fmt.Fprintf(w, "n %d\n", N)
		fmt.Fprintf(w, "k %d\n", len(unknownIdx))
		fmt.Fprintf(w, "limbs %d\n", numLimbs)
		fmt.Fprint(w, "moduli")
		for l := 0; l < numLimbs; l++ {
			fmt.Fprintf(w, " %d", ringQ.SubRings[l].Modulus)
		}
		fmt.Fprint(w, "\nunknown")
		for _, idx := range unknownIdx {
			fmt.Fprintf(w, " %d", idx)
		}
		fmt.Fprint(w, "\ns_true")
		for _, idx := range unknownIdx {
			fmt.Fprintf(w, " %d", trueSecret[idx])
		}
		fmt.Fprint(w, "\n")
		for l := 0; l < numLimbs; l++ {
			fmt.Fprintf(w, "a_%d", l)
			for i := 0; i < N; i++ {
				fmt.Fprintf(w, " %d", aCp.Coeffs[l][i])
			}
			fmt.Fprintf(w, "\nb_%d", l)
			for i := 0; i < N; i++ {
				fmt.Fprintf(w, " %d", bRem.Coeffs[l][i])
			}
			fmt.Fprint(w, "\n")
		}
		w.Flush()
		f.Close()
	}
	fmt.Printf("GENERATED %d instances in %s (prefix=%s, N=%d, k=%d, mode=%s)\n", *trials, *outDir, *prefix, N, *k, *mode)
}
