// blast-rs: a C entry point to tantan's masking probabilities, set up as
// tantan_app.cc's initAlphabet / initScoresAndProbabilities do for DNA
// (default output type). GPL-3.0-or-later, like the tantan sources it
// calls (see COPYING.txt); compiled only with blast-rs's `tantan` feature.
#include "LambdaCalculator.hh"
#include "mcf_alphabet.hh"
#include "mcf_score_matrix.hh"
#include "tantan.hh"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

using namespace mcf;

extern "C" int blastrs_tantan_probabilities(const unsigned char *ascii, size_t len, int max_cycle_length,
                                             double repeat_prob, double repeat_end_prob,
                                             double repeat_offset_prob_decay, int match_score,
                                             int mismatch_cost, int gap_existence_cost,
                                             int gap_extension_cost, float *probabilities) {
  enum { scoreMatrixSize = 64 };
  Alphabet alphabet;
  alphabet.fromString(Alphabet::dna);

  std::vector<int> fast(scoreMatrixSize * scoreMatrixSize);
  std::vector<int *> fastPtrs(scoreMatrixSize);
  std::vector<double> prob(scoreMatrixSize * scoreMatrixSize);
  std::vector<double *> probPtrs(scoreMatrixSize);
  for (int i = 0; i < scoreMatrixSize; ++i) {
    fastPtrs[i] = &fast[i * scoreMatrixSize];
    probPtrs[i] = &prob[i * scoreMatrixSize];
  }

  ScoreMatrix scoreMatrix;
  scoreMatrix.initMatchMismatch(match_score, mismatch_cost, "ACGTU");  // allow for RNA
  scoreMatrix.makeFastMatrix(fastPtrs.data(), scoreMatrixSize, alphabet.lettersToNumbers,
                             scoreMatrix.minScore(), false);
  cbrc::LambdaCalculator matCalc;
  matCalc.calculate(fastPtrs.data(), alphabet.size);
  if (matCalc.isBad()) return -1;
  double matrixLambda = matCalc.lambda();
  for (int i = 0; i < scoreMatrixSize; ++i)
    for (int j = 0; j < scoreMatrixSize; ++j)
      prob[i * scoreMatrixSize + j] = std::exp(matrixLambda * fast[i * scoreMatrixSize + j]);

  double firstGapProb = 0, otherGapProb = 0;
  if (gap_extension_cost > 0) {
    int firstGapCost = gap_existence_cost + gap_extension_cost;
    firstGapProb = std::exp(-matrixLambda * firstGapCost);
    otherGapProb = std::exp(-matrixLambda * gap_extension_cost);
    firstGapProb /= (1 - otherGapProb);
  }

  std::vector<unsigned char> seq(ascii, ascii + len);
  alphabet.encodeInPlace(seq.data(), seq.data() + len);
  std::vector<const double *> lr(probPtrs.begin(), probPtrs.end());
  tantan::getProbabilities(seq.data(), seq.data() + len, max_cycle_length, lr.data(), repeat_prob,
                           repeat_end_prob, repeat_offset_prob_decay, firstGapProb, otherGapProb,
                           probabilities);
  return 0;
}
