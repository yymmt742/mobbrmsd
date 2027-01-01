// Number of the nodes of IsometryOpt of X-GRMSD.
//
// The main loop is that of IsometryOpt_same_size in src/main_function.cpp of
// https://github.com/striwata/X-GRMSD (MIT License, Copyright (c) 2022 Tomohiro Nabika),
// with k = l = 1 and without the mirror image, as it is called by the GRMSD command.
// Only the counters are added. X-GRMSD itself is not modified.
//
// Usage: isometryopt_nodes <problems> <first> <last> [--check]
//   <problems> is written by "test_so3_bb_isometryopt --dump <problems>".
//   Each line of the output is
//     id, subdivided cubes, cubes whose lower bound is computed, RMSD, 1 if the search is finished.
//   --check also runs the original function and compares the RMSD.
#include "basic_function.h"
#include "cube.h"
#include "data_form.h"
#include "local_ICP.h"
#include "main_function.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>

#define PI 3.141592653590

int main(int argc, char **argv) {
  if (argc < 4) return 2;
  ifstream in(argv[1]);
  const int first = atoi(argv[2]), last = atoi(argv[3]);
  const bool check = argc > 4 && strcmp(argv[4], "--check") == 0;
  int n_sample, n;
  if (!(in >> n_sample >> n)) return 2;
  for (int id = 1; id <= n_sample && id <= last; id++) {
    MatrixXd A(3, n), B(3, n);
    for (int i = 0; i < n; i++) {
      for (int k = 0; k < 3; k++) in >> A(k, i);
      for (int k = 0; k < 3; k++) in >> B(k, i);
    }
    if (!in) return 2;
    if (id < first) continue;

    vector<int> label(n, 0);
    vector<MatrixXd> As, Bs;
    MatrixXd Ag = MatrixXd::Zero(3, 1), Bg = MatrixXd::Zero(3, 1);
    vector<vector<int> > a_assign, b_assign;
    Matrix_vector(A, B, As, Bs, label, label, a_assign, b_assign, Ag, Bg);

    Cube Cr;
    Cr.center = vector<double>(3, 0.0);
    Cr.diameter = PI;
    Cr.lower = 0;
    Cr.upper = INFINITY;
    Cr.mirror = 0;
    Cr.count = 0;
    priority_queue<Cube> que;
    que.push(Cr);
    Answer ans = local_AO_same_size(As, Bs, make_rotation(Cr.center, 0), 0, a_assign, b_assign);
    long subdivided = 0, evaluated = 0;
    for (int i = 0; i < 1000000; i++) {
      if (que.size() == 0) break;
      Cube C = que.top();
      que.pop();
      subdivided++;
      vector<Cube> Cs = divide(C);
      for (int j = 0; j < 8; j++) {
        Cube CC = Cs[j];
        if (!check_in_sphere(CC)) continue;
        double E_upper = calculate_upper(CC, As, Bs, CC.mirror);
        CC.upper = E_upper;
        if (E_upper < ans.E) {
          Answer temp_ans = local_AO_same_size(As, Bs, make_rotation(CC.center, CC.mirror), CC.mirror,
                                               a_assign, b_assign);
          if (temp_ans.E < ans.E) ans = temp_ans;
        }
        evaluated++;
        int K = int(CC.count + 1 + 0.01);
        if (calculate_lower_K_best(CC, As, Bs, CC.mirror, ans, CC.lower, K, a_assign, b_assign)) continue;
        que.push(CC);
      }
    }
    const double rmsd = sqrt(ans.E / n);
    printf("%4d %10ld %10ld %18.12f %d\n", id, subdivided, evaluated, rmsd, que.size() == 0 ? 1 : 0);
    fflush(stdout);
    if (check) {
      Answer org = IsometryOpt_same_size(A, B, label, label, false, 1, 1);
      if (fabs(org.E - rmsd) > 1e-9) {
        fprintf(stderr, "id %d: the original function gives %.12f\n", id, org.E);
        return 1;
      }
    }
  }
  return 0;
}
