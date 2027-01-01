package main

import (
	"fmt"
	"math"
	"math/rand"

	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/ring"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

// E5 Utility Arm: Encrypted Logistic-Regression Inference in Lattigo v6 CKKS
// under decryption noise flooding sigma_flood in {0, 0.01, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40}.
func main() {
	params, err := ckks.NewParametersFromLiteral(ckks.ParametersLiteral{
		LogN:            12,
		LogQ:            []int{35, 30, 30, 30, 30},
		LogP:            []int{61, 61},
		LogDefaultScale: 30,
		Xs:              ring.Ternary{P: 2.0 / 3.0},
	})
	if err != nil {
		panic(err)
	}
	slots := params.MaxSlots() // 2048 samples batched in 1 ciphertext!
	kgen := rlwe.NewKeyGenerator(params)
	sk, pk := kgen.GenKeyPairNew()
	rlk := kgen.GenRelinearizationKeyNew(sk)
	evk := rlwe.NewMemEvaluationKeySet(rlk)
	enc := ckks.NewEncoder(params)
	encryptor := rlwe.NewEncryptor(params, pk)
	decryptor := rlwe.NewDecryptor(params, sk)
	eval := ckks.NewEvaluator(params, evk)

	// Generate 2048 standardized 2D logistic-regression samples with true linear boundary z = w1*x1 + w2*x2
	rng := rand.New(rand.NewSource(2027))
	x1 := make([]complex128, slots)
	x2 := make([]complex128, slots)
	w1, w2 := 0.85, -0.65
	trueLabel := make([]int, slots)
	refScore := make([]float64, slots)

	for i := 0; i < slots; i++ {
		v1 := rng.NormFloat64() * 0.8
		v2 := rng.NormFloat64() * 0.8
		x1[i] = complex(v1, 0)
		x2[i] = complex(v2, 0)
		z := w1*v1 + w2*v2
		// Sigmoid probability: 1 / (1 + exp(-z))
		p := 1.0 / (1.0 + math.Exp(-z))
		refScore[i] = p
		if z >= 0 {
			trueLabel[i] = 1
		}
	}

	pt1 := ckks.NewPlaintext(params, params.MaxLevel())
	pt2 := ckks.NewPlaintext(params, params.MaxLevel())
	_ = enc.Encode(x1, pt1)
	_ = enc.Encode(x2, pt2)
	ct1, _ := encryptor.EncryptNew(pt1)
	ct2, _ := encryptor.EncryptNew(pt2)

	// Homomorphic linear score: ctZ = w1*ct1 + w2*ct2
	ctW1, _ := eval.MulNew(ct1, w1)
	_ = eval.Rescale(ctW1, ctW1)
	ctW2, _ := eval.MulNew(ct2, w2)
	_ = eval.Rescale(ctW2, ctW2)
	ctZ, _ := eval.AddNew(ctW1, ctW2)

	// Degree-3 sigmoid approximation: 0.5 + 0.197*z - 0.004*z^3
	ctZ2, _ := eval.MulRelinNew(ctZ, ctZ)
	_ = eval.Rescale(ctZ2, ctZ2)
	ctZ3, _ := eval.MulRelinNew(ctZ2, ctZ)
	_ = eval.Rescale(ctZ3, ctZ3)

	ctLin, _ := eval.MulNew(ctZ, 0.197)
	_ = eval.Rescale(ctLin, ctLin)
	ctCub, _ := eval.MulNew(ctZ3, -0.004)
	_ = eval.Rescale(ctCub, ctCub)
	ctOut, _ := eval.AddNew(ctLin, ctCub)
	_ = eval.Add(ctOut, 0.5, ctOut)

	ptDec := decryptor.DecryptNew(ctOut)
	baseSlots := make([]complex128, slots)
	_ = enc.Decode(ptDec, baseSlots)

	sigmas := []float64{0.0, 0.01, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40}
	fmt.Println("=== E5: UTILITY COST OF NOISE FLOODING (CKKS Logistic Regression, 2048 samples) ===")
	for _, sig := range sigmas {
		maxInf := 0.0
		sqSum := 0.0
		correct := 0
		for i := 0; i < slots; i++ {
			noisy := real(baseSlots[i]) + rng.NormFloat64()*sig
			errVal := math.Abs(noisy - refScore[i])
			if errVal > maxInf {
				maxInf = errVal
			}
			sqSum += errVal * errVal
			pred := 0
			if noisy >= 0.5 {
				pred = 1
			}
			if pred == trueLabel[i] {
				correct++
			}
		}
		rmse := math.Sqrt(sqSum / float64(slots))
		precBits := -math.Log2(rmse)
		acc := 100.0 * float64(correct) / float64(slots)
		fmt.Printf("sigma_flood=%.2f | max_linf=%.4f | rmse=%.5f | eff_bits=%.2f | task_acc=%.2f%%\n",
			sig, maxInf, rmse, precBits, acc)
	}
}
