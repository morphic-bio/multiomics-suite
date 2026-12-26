#include "test.hpp"

#include "msa/numpy_random.hpp"

// Expected values from numpy 1.26.4 (numpy.random.RandomState) and pynndescent 0.6.0
// (utils.tau_rand_int, utils.tau_rand) through their public interfaces, printed by
// validation/scanpy_compat/print_unit_test_values.py. tests/python/test_scanpy_compat.py and
// validation/scanpy_compat/check_numpy_random.py compare long streams against numpy itself.
namespace {
struct Expected {
  uint32_t seed;
  uint32_t u32[6];
  double sample[6], uniform[6];
  int64_t randint17[8], randint_tau[6], randint_wide[6];
  double normal[7];
  int64_t permutation[10], choice[5];
  int32_t tau_int[6];
  float tau_float[4];
};
const Expected kExpected[] = {
    {0u,
     {2357136044u, 2546248239u, 3071714933u, 3626093760u, 2588848963u, 3684848379u},
     {0x1.18fe1565f12a8p-1, 0x1.6e2d4cf608733p-1, 0x1.349d66b6e894bp-1, 0x1.16faedb6395f5p-1, 0x1.b1d2904fd0ef6p-2, 0x1.4ab2a21899b5bp-1},
     {0x1.8fe1565f12a80p-4, 0x1.b8b533d821cccp-2, 0x1.a4eb35b744a58p-3, 0x1.6faedb6395f50p-4, -0x1.38b5bec0bc428p-3, 0x1.2aca886266d6cp-2},
     {12LL, 15LL, 0LL, 3LL, 3LL, 7LL, 9LL, 4LL},
     {209652397LL, 398764592LL, 924231286LL, 1478610113LL, 441365316LL, 1537364732LL},
     {2546248234LL, 1277901394LL, 243580371LL, 1171049863LL, 2051556028LL, 3488238114LL},
     {0x1.c398ef3e5cfa5p+0, 0x1.99c2cfacc8953p-2, 0x1.f51d25222c9abp-1, 0x1.1ed5969e3314ep+1, 0x1.de1847cb13ddap+0, -0x1.f45dc42a58c82p-1, 0x1.e671fd33295e9p-1},
     {2LL, 8LL, 4LL, 9LL, 1LL, 6LL, 7LL, 3LL, 0LL, 5LL},
     {18LL, 1LL, 19LL, 8LL, 10LL},
     {-1072592141, -2120939281, 811655495, 980995503, -2090072030, -2098370598},
     {0x1.511e58p-1f, 0x1.a4f896p-3f, 0x1.99b93ep-1f, 0x1.1fcee8p-1f}},
    {42u,
     {1608637542u, 3421126067u, 4083286876u, 787846414u, 3143890026u, 3348747335u},
     {0x1.7f8771e5f51ecp-2, 0x1.e6c4068bbd654p-1, 0x1.76c7e8f1e6751p-1, 0x1.32835d6632cb0p-1, 0x1.3f86b37222184p-3, 0x1.3f7a0e1997f4cp-3},
     {-0x1.00f11c3415c28p-2, 0x1.cd880d177aca8p-1, 0x1.db1fa3c799d44p-2, 0x1.941aeb3196580p-3, -0x1.603ca646eef3ep-1, -0x1.6042f8f33405ap-1},
     {6LL, 14LL, 10LL, 7LL, 6LL, 10LL, 10LL, 3LL},
     {-538846105LL, 1273642420LL, 1935803229LL, -1359637233LL, 996406379LL, 1201263688LL},
     {3421126062LL, 787846409LL, 3348747330LL, 2563451919LL, 1914837108LL, 429389009LL},
     {0x1.fca2a28a9307cp-2, -0x1.1b2a505de052ap-3, 0x1.4b9dd50245e68p-1, 0x1.85e548e01aa2bp+0, -0x1.df8bcdf57a640p-3, -0x1.df8332670db3bp-3, 0x1.94474a8407408p+0},
     {8LL, 1LL, 5LL, 0LL, 7LL, 2LL, 9LL, 4LL, 3LL, 6LL},
     {0LL, 17LL, 15LL, 1LL, 8LL},
     {1512524284, -1869814856, -86469464, 604100009, 487691773, 903875346},
     {0x1.540432p-4f, 0x1.0ebd38p-1f, 0x1.3b0496p-1f, 0x1.536b2p-2f}},
    {4294967295u,
     {419326371u, 479346978u, 3918654476u, 2416749639u, 3388880820u, 2260532800u},
     {0x1.8fe69a3924820p-4, 0x1.d323d824032b1p-1, 0x1.93fc6f61af3f9p-1, 0x1.8f5ca1b151c07p-1, 0x1.25ec7244bbf80p-6, 0x1.f06314e047dc9p-1},
     {-0x1.9c065971b6df8p-1, 0x1.a647b04806562p-1, 0x1.27f8dec35e7f2p-1, 0x1.1eb94362a380ep-1, -0x1.eda138dbb4408p-1, 0x1.e0c629c08fb92p-1},
     {3LL, 2LL, 12LL, 7LL, 0LL, 0LL, 11LL, 11LL},
     {-1728157276LL, -1668136669LL, 1771170829LL, 269265992LL, 1241397173LL, 113049153LL},
     {4774314269LL, 2416749634LL, 2260532795LL, 3309765109LL, 2987145318LL, 2804808786LL},
     {0x1.4bfc38c486d8ap-1, 0x1.56b192e507eeep-1, -0x1.149e836f192fdp+0, 0x1.23543dec5a0fcp-2, 0x1.d27bf27c6aaafp-4, 0x1.bc38efd644bd1p-1, -0x1.68a93f10b89eep-5},
     {6LL, 9LL, 5LL, 1LL, 8LL, 0LL, 7LL, 4LL, 2LL, 3LL},
     {11LL, 17LL, 19LL, 15LL, 1LL},
     {-138746721, 1890996551, 1797595893, 1749138150, 1441008189, 9861555},
     {0x1.1ef01cp-4f, 0x1.fcf69p-1f, 0x1.d78852p-2f, 0x1.8209bcp-1f}},
};
}  // namespace

TEST(numpy_random_state_streams) {
  for (const Expected& e : kExpected) {
    {
      msa::NumpyRandomState rs(e.seed);
      for (uint32_t x : e.u32) CHECK_EQ(rs.next_uint32(), x);
    }
    {
      msa::NumpyRandomState rs(e.seed);
      for (double x : e.sample) CHECK_EQ(rs.random_sample(), x);
    }
    {
      msa::NumpyRandomState rs(e.seed);
      for (double x : e.uniform) CHECK_EQ(rs.uniform(-1.0, 1.0), x);
    }
    {
      msa::NumpyRandomState rs(e.seed);
      for (int64_t x : e.randint17) CHECK_EQ(rs.randint(0, 17), x);
    }
    {
      msa::NumpyRandomState rs(e.seed);
      for (int64_t x : e.randint_tau) CHECK_EQ(rs.randint(-2147483647LL, 2147483646LL), x);
    }
    {
      msa::NumpyRandomState rs(e.seed);
      for (int64_t x : e.randint_wide) CHECK_EQ(rs.randint(-5, 5000000000LL), x);
    }
    {
      msa::NumpyRandomState rs(e.seed);
      for (double x : e.normal) CHECK_EQ(rs.standard_normal(), x);
    }
    {
      msa::NumpyRandomState rs(e.seed);
      const std::vector<int64_t> p = rs.permutation(10);
      for (int i = 0; i < 10; ++i) CHECK_EQ(p[i], e.permutation[i]);
    }
    {
      msa::NumpyRandomState rs(e.seed);
      const std::vector<int64_t> c = rs.choice(20, 5, false);
      for (int i = 0; i < 5; ++i) CHECK_EQ(c[i], e.choice[i]);
    }
    {
      msa::NumpyRandomState rs(e.seed);
      msa::TauRandState t = msa::tau_state_from(rs);
      for (int i = 0; i < 3; ++i) CHECK_EQ(t.s[i], e.randint_tau[i]);
      for (int32_t x : e.tau_int) CHECK_EQ(msa::tau_rand_int(t), x);
      for (float x : e.tau_float) CHECK_EQ(msa::tau_rand(t), x);
    }
  }
}

TEST(numpy_random_state_normal_keeps_second_value) {
  // standard_normal draws pairs: the second value of a pair is returned by the next call, also
  // after other draws in between (numpy keeps it in the generator's state).
  msa::NumpyRandomState a(7), b(7);
  const double first = a.standard_normal();
  const double second = a.standard_normal();
  CHECK_EQ(b.standard_normal(), first);
  (void)b.uniform(0.0, 1.0);
  (void)b.randint(0, 1000);
  CHECK_EQ(b.standard_normal(), second);
  // normal(loc, scale) is loc + scale * standard_normal()
  msa::NumpyRandomState c(7);
  CHECK_EQ(c.normal(1.5, 0.25), 1.5 + 0.25 * first);
}

TEST(numpy_random_state_randint_ranges) {
  msa::NumpyRandomState rs(123);
  for (int i = 0; i < 2000; ++i) {
    const int64_t v = rs.randint(-3, 4);
    CHECK(v >= -3 && v < 4);
    const int64_t w = rs.randint(0, 5000000000LL);
    CHECK(w >= 0 && w < 5000000000LL);
  }
  CHECK_EQ(rs.randint(9, 10), int64_t{9});
  const std::vector<int64_t> p = rs.permutation(50);
  std::vector<int> seen(50, 0);
  for (int64_t v : p) seen[v] += 1;
  for (int s : seen) CHECK_EQ(s, 1);
  CHECK_EQ(rs.permutation(0).size(), size_t{0});
  CHECK_EQ(rs.permutation(1)[0], int64_t{0});
}
