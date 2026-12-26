// Generated from public R exports by make_unit_fixtures.py.
#include "test.hpp"
#include "msa/regulatory.hpp"
#include "msa/regulatory_rng.hpp"
using namespace msa;
TEST(regulatory_weighted_R_fixture_2) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1};
 const std::vector<int64_t> expected={0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.37212389963679,0.572853363351896,0.908207789994776,0.201681931037456}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_14) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1};
 const std::vector<int64_t> expected={0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.937075413297862,0.286139534786344,0.830447626067325,0.641745518893003}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_22) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1};
 const std::vector<int64_t> expected={0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.37212389963679,0.572853363351896,0.908207789994776,0.201681931037456}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_34) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1};
 const std::vector<int64_t> expected={0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.937075413297862,0.286139534786344,0.830447626067325,0.641745518893003}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_42) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1};
 const std::vector<int64_t> expected={0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.37212389963679,0.572853363351896,0.908207789994776,0.201681931037456}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_54) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1};
 const std::vector<int64_t> expected={0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.937075413297862,0.286139534786344,0.830447626067325,0.641745518893003}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_62) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1};
 const std::vector<int64_t> expected={0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.37212389963679,0.572853363351896,0.908207789994776,0.201681931037456}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_74) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1};
 const std::vector<int64_t> expected={0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.937075413297862,0.286139534786344,0.830447626067325,0.641745518893003}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_82) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={0.866877899750182};
 const std::vector<int64_t> expected={0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.37212389963679,0.572853363351896,0.908207789994776,0.201681931037456}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_94) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={0.866877899750182};
 const std::vector<int64_t> expected={0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.937075413297862,0.286139534786344,0.830447626067325,0.641745518893003}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_202) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1,1,1};
 const std::vector<int64_t> expected={1,2,0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.908207789994776,0.201681931037456,0.898389684967697,0.944675268605351}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_214) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1,1,1};
 const std::vector<int64_t> expected={0,2,1};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.830447626067325,0.641745518893003,0.519095949130133,0.736588314641267}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_222) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1,2,3};
 const std::vector<int64_t> expected={2,1,0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.908207789994776,0.201681931037456,0.898389684967697,0.944675268605351}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_234) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1,2,3};
 const std::vector<int64_t> expected={0,1,2};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.830447626067325,0.641745518893003,0.519095949130133,0.736588314641267}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_242) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1,2,3};
 const std::vector<int64_t> expected={2,1,0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.908207789994776,0.201681931037456,0.898389684967697,0.944675268605351}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_254) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1,2,3};
 const std::vector<int64_t> expected={0,1,2};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.830447626067325,0.641745518893003,0.519095949130133,0.736588314641267}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_262) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1,0,0};
 const std::vector<int64_t> expected={0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.37212389963679,0.572853363351896,0.908207789994776,0.201681931037456}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_274) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1,0,0};
 const std::vector<int64_t> expected={0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.937075413297862,0.286139534786344,0.830447626067325,0.641745518893003}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_282) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={0.866877899750182,0.751477293075286,0.651439057531056};
 const std::vector<int64_t> expected={0,1,2};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.908207789994776,0.201681931037456,0.898389684967697,0.944675268605351}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_294) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={0.866877899750182,0.751477293075286,0.651439057531056};
 const std::vector<int64_t> expected={2,1,0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.830447626067325,0.641745518893003,0.519095949130133,0.736588314641267}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_602) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1};
 const std::vector<int64_t> expected={5,7,11,16,3,15,0,10,9,1,4,6,13,8,14,2,12};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.991906094830483,0.380035179434344,0.777445221319795,0.934705231105909}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_614) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1};
 const std::vector<int64_t> expected={16,15,5,13,10,8,12,2,9,11,6,14,0,3,4,7,1};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.117487361654639,0.474997081561014,0.560332746244967,0.904031387297437}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_622) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17};
 const std::vector<int64_t> expected={14,12,9,4,15,3,2,8,10,16,13,11,5,7,1,6,0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.991906094830483,0.380035179434344,0.777445221319795,0.934705231105909}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_634) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17};
 const std::vector<int64_t> expected={4,3,14,7,10,12,8,16,9,6,13,5,1,15,11,0,2};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.117487361654639,0.474997081561014,0.560332746244967,0.904031387297437}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_642) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2};
 const std::vector<int64_t> expected={11,2,4,15,5,9,3,10,1,14,8,13,6,16,0,7,12};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.991906094830483,0.380035179434344,0.777445221319795,0.934705231105909}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_654) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2};
 const std::vector<int64_t> expected={15,9,11,16,1,13,10,14,4,7,8,12,0,5,2,3,6};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.117487361654639,0.474997081561014,0.560332746244967,0.904031387297437}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_662) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0};
 const std::vector<int64_t> expected={0,15,9,3,6,12};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.944675268605351,0.660797792486846,0.62911404389888,0.0617862704675645}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_674) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0};
 const std::vector<int64_t> expected={3,9,0,12,15,6};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.736588314641267,0.13466659723781,0.656992290401831,0.705064784036949}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_682) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={0.866877899750182,0.751477293075286,0.651439057531056,0.564718122007759,0.489541659556953,0.42437284567695,0.367879441171442,0.31890655732397,0.276453046629564,0.239651036441776,0.207748187143601,0.180092312147952,0.156118045315971,0.135335283236613,0.117319166094251,0.101701392304227,0.0881626893623575};
 const std::vector<int64_t> expected={1,3,6,13,0,12,15,8,7,2,4,5,11,10,14,9,16};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.991906094830483,0.380035179434344,0.777445221319795,0.934705231105909}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_694) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={0.866877899750182,0.751477293075286,0.651439057531056,0.564718122007759,0.489541659556953,0.42437284567695,0.367879441171442,0.31890655732397,0.276453046629564,0.239651036441776,0.207748187143601,0.180092312147952,0.156118045315971,0.135335283236613,0.117319166094251,0.101701392304227,0.0881626893623575};
 const std::vector<int64_t> expected={12,13,1,9,5,4,7,0,8,10,3,11,16,2,6,15,14};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.117487361654639,0.474997081561014,0.560332746244967,0.904031387297437}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_902) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1};
 const std::vector<int64_t> expected={18,25,39,60,13,58,62,43,40,4,14,11,46,26,51,32,48,0,23,50,61,12,41,7,17,27,1,28,56,22,33,38,34,9,54,45,53,6,47,24,55,37,52,31,30,49,2,21,44,42,20,63,16,8,3,5,19,36,57,29,64,15,35,10,59};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.258016780717298,0.478545248275623,0.766310670645908,0.0842469143681228}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_914) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1};
 const std::vector<int64_t> expected={60,61,19,53,41,33,47,8,42,45,28,46,62,15,27,63,64,6,29,34,56,9,0,57,4,30,22,54,24,50,40,48,18,37,1,49,2,12,55,32,20,23,3,59,25,58,44,35,52,26,14,13,17,39,5,38,36,10,11,31,43,51,21,16,7};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.18947393540293,0.271286614704877,0.828158485237509,0.693204820388928}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_922) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65};
 const std::vector<int64_t> expected={55,50,41,18,58,20,13,36,38,63,57,59,33,48,28,44,31,4,49,26,14,56,35,61,52,46,64,43,17,47,39,30,40,54,19,27,22,60,24,42,15,29,21,34,37,12,62,32,16,23,45,7,51,53,25,11,9,6,5,8,1,10,3,2,0};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.258016780717298,0.478545248275623,0.766310670645908,0.0842469143681228}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_934) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65};
 const std::vector<int64_t> expected={18,15,55,27,39,45,33,60,37,34,48,32,14,57,47,13,7,62,46,42,19,61,4,12,63,43,50,20,49,24,29,25,52,35,64,22,59,54,11,36,44,41,58,5,38,8,16,28,6,30,51,53,31,17,56,21,23,40,26,9,3,0,2,10,1};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.18947393540293,0.271286614704877,0.828158485237509,0.693204820388928}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_942) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2};
 const std::vector<int64_t> expected={23,8,28,45,56,48,18,55,4,35,47,17,16,20,1,22,19,0,62,31,9,38,37,44,2,32,5,46,24,59,43,34,49,50,12,7,6,14,60,52,21,64,54,58,10,51,29,25,27,30,13,33,41,53,11,26,40,39,63,57,3,61,36,42,15};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.258016780717298,0.478545248275623,0.766310670645908,0.0842469143681228}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_954) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2};
 const std::vector<int64_t> expected={21,39,53,31,4,13,16,11,58,61,20,64,18,47,59,36,15,14,32,25,24,44,0,42,35,52,41,12,62,60,40,1,26,37,5,27,29,50,45,10,8,22,38,63,49,33,51,34,3,55,2,23,28,57,17,30,7,56,43,6,54,9,19,46,48};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.18947393540293,0.271286614704877,0.828158485237509,0.693204820388928}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_962) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0};
 const std::vector<int64_t> expected={36,21,63,42,39,45,48,33,0,27,3,51,30,9,54,57,6,24,60,15,12,18};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.651673766085878,0.125555095961317,0.267220668727532,0.386114092543721}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_974) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0};
 const std::vector<int64_t> expected={42,45,36,6,33,9,15,51,63,30,12,0,48,39,60,24,54,27,3,21,57,18};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.988891728920862,0.946668232558295,0.0824375580996275,0.514211784349754}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_982) {
 DoubletFinderRng rng(1);
 const std::vector<double> weights={0.866877899750182,0.751477293075286,0.651439057531056,0.564718122007759,0.489541659556953,0.42437284567695,0.367879441171442,0.31890655732397,0.276453046629564,0.239651036441776,0.207748187143601,0.180092312147952,0.156118045315971,0.135335283236613,0.117319166094251,0.101701392304227,0.0881626893623575,0.0764262869907681,0.0662522591522617,0.0574326192676173,0.0497870683678639,0.0431593092614526,0.0374138513672366,0.0324332408947955,0.028115659748972,0.0243728440732796,0.0211282798811833,0.0183156388887342,0.0158774225724486,0.0137637867330504,0.0119315225357561,0.0103431731966183,0.0089662682574368,0.00777265979560354,0.00673794699908547,0.00584097734319525,0.00506341417175749,0.00438936184277844,0.00380504077551136,0.00329850575593909,0.00285940174202237,0.00247875217666636,0.00214877548090972,0.00186272597592571,0.00161475598182058,0.00139979627412967,0.00121345245419566,0.00105191511493984,0.000911881965554516,0.000790490323119966,0.000685258591079079,0.0005940355282204,0.000514956271080691,0.000446404210737614,0.000386977944643861,0.000335462627902512,0.000290805138320806,0.000252092547544101,0.000218533458157703,0.000189441825232894,0.000164222931582732,0.000142361230021257,0.00012340980408668,0.000106981231775242,9.27396655140092e-05};
 const std::vector<int64_t> expected={2,3,7,18,1,19,23,10,9,0,5,4,15,11,17,12,16,44,8,22,32,6,24,13,14,25,20,27,39,26,29,31,30,21,42,37,41,28,40,35,47,38,46,36,34,51,33,49,54,52,48,58,45,43,50,53,56,59,61,57,64,55,62,60,63};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.258016780717298,0.478545248275623,0.766310670645908,0.0842469143681228}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_weighted_R_fixture_994) {
 DoubletFinderRng rng(42);
 const std::vector<double> weights={0.866877899750182,0.751477293075286,0.651439057531056,0.564718122007759,0.489541659556953,0.42437284567695,0.367879441171442,0.31890655732397,0.276453046629564,0.239651036441776,0.207748187143601,0.180092312147952,0.156118045315971,0.135335283236613,0.117319166094251,0.101701392304227,0.0881626893623575,0.0764262869907681,0.0662522591522617,0.0574326192676173,0.0497870683678639,0.0431593092614526,0.0374138513672366,0.0324332408947955,0.028115659748972,0.0243728440732796,0.0211282798811833,0.0183156388887342,0.0158774225724486,0.0137637867330504,0.0119315225357561,0.0103431731966183,0.0089662682574368,0.00777265979560354,0.00673794699908547,0.00584097734319525,0.00506341417175749,0.00438936184277844,0.00380504077551136,0.00329850575593909,0.00285940174202237,0.00247875217666636,0.00214877548090972,0.00186272597592571,0.00161475598182058,0.00139979627412967,0.00121345245419566,0.00105191511493984,0.000911881965554516,0.000790490323119966,0.000685258591079079,0.0005940355282204,0.000514956271080691,0.000446404210737614,0.000386977944643861,0.000335462627902512,0.000290805138320806,0.000252092547544101,0.000218533458157703,0.000189441825232894,0.000164222931582732,0.000142361230021257,0.00012340980408668,0.000106981231775242,9.27396655140092e-05};
 const std::vector<int64_t> expected={17,19,2,12,7,5,9,0,8,11,4,13,25,1,6,29,37,3,16,18,30,10,48,36,14,22,20,35,21,32,27,31,15,28,23,41,24,26,51,40,34,39,33,60,43,58,54,46,61,45,42,38,47,55,44,56,53,49,50,57,59,64,62,52,63};
 CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);
 for(double value:std::vector<double>{0.18947393540293,0.271286614704877,0.828158485237509,0.693204820388928}) CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_chromvar_alias_R_fixture_31) {
 DoubletFinderRng rng(1);
 const std::vector<int> membership={3,1,4,2,0};
 const std::vector<double> density={1,1,1,1,1};
 const std::vector<std::vector<double>> prob={{1,1,1,1,1},{1,1,1,1,1},{1,1,1,1,1},{1,1,1,1,1},{1,1,1,1,1}};
 const std::vector<std::vector<int64_t>> expected={{1,3,0,1,1,0,1},{3,3,0,1,0,3,1},{4,1,2,2,2,0,4},{3,2,3,4,1,3,4},{1,1,2,4,1,4,4}};
 for(size_t from=0;from<density.size();++from) {
  if(density[from]==0)continue;std::vector<double>w(membership.size());
  for(size_t i=0;i<w.size();++i)w[i]=prob[from][membership[i]]/density[membership[i]];
  ChromvarAliasSampler sampler(w);
  for(size_t p=0;p<w.size();++p)if(membership[p]==from)
   for(auto expected_draw:expected[p])CHECK_EQ(sampler.draw(rng),expected_draw);
 }
 for(double value:std::vector<double>{0.668466738192365,0.79423986072652,0.107943625887856,0.723710946040228})CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_chromvar_alias_R_fixture_37) {
 DoubletFinderRng rng(42);
 const std::vector<int> membership={3,1,4,2,0};
 const std::vector<double> density={1,1,1,1,1};
 const std::vector<std::vector<double>> prob={{1,1,1,1,1},{1,1,1,1,1},{1,1,1,1,1},{1,1,1,1,1},{1,1,1,1,1}};
 const std::vector<std::vector<int64_t>> expected={{0,4,4,0,2,1,4},{0,3,3,2,3,4,1},{2,4,3,4,1,3,0},{2,4,4,0,2,2,4},{4,4,1,4,3,2,3}};
 for(size_t from=0;from<density.size();++from) {
  if(density[from]==0)continue;std::vector<double>w(membership.size());
  for(size_t i=0;i<w.size();++i)w[i]=prob[from][membership[i]]/density[membership[i]];
  ChromvarAliasSampler sampler(w);
  for(size_t p=0;p<w.size();++p)if(membership[p]==from)
   for(auto expected_draw:expected[p])CHECK_EQ(sampler.draw(rng),expected_draw);
 }
 for(double value:std::vector<double>{0.832916080253199,0.00733414688147604,0.207658972823992,0.906601407798007})CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_chromvar_alias_R_fixture_41) {
 DoubletFinderRng rng(1);
 const std::vector<int> membership={3,1,4,2,0};
 const std::vector<double> density={1,1,1,1,1};
 const std::vector<std::vector<double>> prob={{1,0.606530659712633,0.135335283236613,0.0111089965382423,0.000335462627902512},{0.606530659712633,1,0.606530659712633,0.135335283236613,0.0111089965382423},{0.135335283236613,0.606530659712633,1,0.606530659712633,0.135335283236613},{0.0111089965382423,0.135335283236613,0.606530659712633,1,0.606530659712633},{0.000335462627902512,0.0111089965382423,0.135335283236613,0.606530659712633,1}};
 const std::vector<std::vector<int64_t>> expected={{1,3,0,3,3,0,3},{3,3,4,1,4,1,1},{2,2,0,0,0,0,2},{1,3,1,3,0,1,3},{1,1,4,4,1,4,4}};
 for(size_t from=0;from<density.size();++from) {
  if(density[from]==0)continue;std::vector<double>w(membership.size());
  for(size_t i=0;i<w.size();++i)w[i]=prob[from][membership[i]]/density[membership[i]];
  ChromvarAliasSampler sampler(w);
  for(size_t p=0;p<w.size();++p)if(membership[p]==from)
   for(auto expected_draw:expected[p])CHECK_EQ(sampler.draw(rng),expected_draw);
 }
 for(double value:std::vector<double>{0.668466738192365,0.79423986072652,0.107943625887856,0.723710946040228})CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_chromvar_alias_R_fixture_47) {
 DoubletFinderRng rng(42);
 const std::vector<int> membership={3,1,4,2,0};
 const std::vector<double> density={1,1,1,1,1};
 const std::vector<std::vector<double>> prob={{1,0.606530659712633,0.135335283236613,0.0111089965382423,0.000335462627902512},{0.606530659712633,1,0.606530659712633,0.135335283236613,0.0111089965382423},{0.135335283236613,0.606530659712633,1,0.606530659712633,0.135335283236613},{0.0111089965382423,0.135335283236613,0.606530659712633,1,0.606530659712633},{0.000335462627902512,0.0111089965382423,0.135335283236613,0.606530659712633,1}};
 const std::vector<std::vector<int64_t>> expected={{0,2,2,0,0,3,2},{4,3,1,3,1,1,1},{2,2,2,2,2,2,0},{3,3,3,0,3,3,3},{4,4,1,4,3,4,1}};
 for(size_t from=0;from<density.size();++from) {
  if(density[from]==0)continue;std::vector<double>w(membership.size());
  for(size_t i=0;i<w.size();++i)w[i]=prob[from][membership[i]]/density[membership[i]];
  ChromvarAliasSampler sampler(w);
  for(size_t p=0;p<w.size();++p)if(membership[p]==from)
   for(auto expected_draw:expected[p])CHECK_EQ(sampler.draw(rng),expected_draw);
 }
 for(double value:std::vector<double>{0.832916080253199,0.00733414688147604,0.207658972823992,0.906601407798007})CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_chromvar_alias_R_fixture_51) {
 DoubletFinderRng rng(1);
 const std::vector<int> membership={3,1,4,2,0};
 const std::vector<double> density={1,1,1,1,1};
 const std::vector<std::vector<double>> prob={{1,0.000240369476419514,3.338237795365e-15,2.67863696180808e-33,1.2418498224782e-58},{0.000240369476419514,1,0.000240369476419514,3.338237795365e-15,2.67863696180808e-33},{3.338237795365e-15,0.000240369476419514,1,0.000240369476419514,3.338237795365e-15},{2.67863696180808e-33,3.338237795365e-15,0.000240369476419514,1,0.000240369476419514},{1.2418498224782e-58,2.67863696180808e-33,3.338237795365e-15,0.000240369476419514,1}};
 const std::vector<std::vector<int64_t>> expected={{0,0,0,0,0,0,0},{1,1,1,1,1,1,1},{2,2,2,2,2,2,2},{3,3,3,3,3,3,3},{4,4,4,4,4,4,4}};
 for(size_t from=0;from<density.size();++from) {
  if(density[from]==0)continue;std::vector<double>w(membership.size());
  for(size_t i=0;i<w.size();++i)w[i]=prob[from][membership[i]]/density[membership[i]];
  ChromvarAliasSampler sampler(w);
  for(size_t p=0;p<w.size();++p)if(membership[p]==from)
   for(auto expected_draw:expected[p])CHECK_EQ(sampler.draw(rng),expected_draw);
 }
 for(double value:std::vector<double>{0.668466738192365,0.79423986072652,0.107943625887856,0.723710946040228})CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_chromvar_alias_R_fixture_57) {
 DoubletFinderRng rng(42);
 const std::vector<int> membership={3,1,4,2,0};
 const std::vector<double> density={1,1,1,1,1};
 const std::vector<std::vector<double>> prob={{1,0.000240369476419514,3.338237795365e-15,2.67863696180808e-33,1.2418498224782e-58},{0.000240369476419514,1,0.000240369476419514,3.338237795365e-15,2.67863696180808e-33},{3.338237795365e-15,0.000240369476419514,1,0.000240369476419514,3.338237795365e-15},{2.67863696180808e-33,3.338237795365e-15,0.000240369476419514,1,0.000240369476419514},{1.2418498224782e-58,2.67863696180808e-33,3.338237795365e-15,0.000240369476419514,1}};
 const std::vector<std::vector<int64_t>> expected={{0,0,0,0,0,0,0},{1,1,1,1,1,1,1},{2,2,2,2,2,2,2},{3,3,3,3,3,3,3},{4,4,4,4,4,4,4}};
 for(size_t from=0;from<density.size();++from) {
  if(density[from]==0)continue;std::vector<double>w(membership.size());
  for(size_t i=0;i<w.size();++i)w[i]=prob[from][membership[i]]/density[membership[i]];
  ChromvarAliasSampler sampler(w);
  for(size_t p=0;p<w.size();++p)if(membership[p]==from)
   for(auto expected_draw:expected[p])CHECK_EQ(sampler.draw(rng),expected_draw);
 }
 for(double value:std::vector<double>{0.832916080253199,0.00733414688147604,0.207658972823992,0.906601407798007})CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_chromvar_alias_R_fixture_91) {
 DoubletFinderRng rng(1);
 const std::vector<int> membership={3,6,2,5,1,4,0,3,6,2,5,1,4,0,3,6,2};
 const std::vector<double> density={2,2,3,3,2,2,3};
 const std::vector<std::vector<double>> prob={{1,1,1,1,1,1,1},{1,1,1,1,1,1,1},{1,1,1,1,1,1,1},{1,1,1,1,1,1,1},{1,1,1,1,1,1,1},{1,1,1,1,1,1,1},{1,1,1,1,1,1,1}};
 const std::vector<std::vector<int64_t>> expected={{11,8,14,7,4,1,1},{13,10,11,6,4,6,10},{14,5,8,10,8,3,14},{5,3,12,2,4,2,4},{13,8,12,6,6,13,10},{5,14,3,5,8,15,14},{4,6,9,15,3,15,16},{5,11,11,4,15,3,7},{3,2,8,15,10,16,12},{11,13,13,12,4,6,11},{1,4,10,13,13,7,4},{3,11,2,4,6,0,6},{6,13,16,7,12,6,5},{11,10,1,3,3,11,6},{5,11,4,8,13,1,10},{6,7,2,0,12,1,7},{13,9,9,13,0,8,12}};
 for(size_t from=0;from<density.size();++from) {
  if(density[from]==0)continue;std::vector<double>w(membership.size());
  for(size_t i=0;i<w.size();++i)w[i]=prob[from][membership[i]]/density[membership[i]];
  ChromvarAliasSampler sampler(w);
  for(size_t p=0;p<w.size();++p)if(membership[p]==from)
   for(auto expected_draw:expected[p])CHECK_EQ(sampler.draw(rng),expected_draw);
 }
 for(double value:std::vector<double>{0.640101045137271,0.991838620044291,0.495593577856198,0.484349524369463})CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_chromvar_alias_R_fixture_97) {
 DoubletFinderRng rng(42);
 const std::vector<int> membership={3,6,2,5,1,4,0,3,6,2,5,1,4,0,3,6,2};
 const std::vector<double> density={2,2,3,3,2,2,3};
 const std::vector<std::vector<double>> prob={{1,1,1,1,1,1,1},{1,1,1,1,1,1,1},{1,1,1,1,1,1,1},{1,1,1,1,1,1,1},{1,1,1,1,1,1,1},{1,1,1,1,1,1,1},{1,1,1,1,1,1,1}};
 const std::vector<std::vector<int64_t>> expected={{10,5,3,6,13,0,12},{12,10,10,3,3,6,16},{7,14,12,13,6,11,0},{13,9,3,1,1,5,11},{12,10,16,13,8,9,15},{0,2,3,8,3,12,0},{15,10,4,14,4,11,12},{11,12,4,8,11,16,5},{16,12,12,9,0,10,14},{14,0,3,15,10,6,7},{0,3,10,15,12,5,8},{2,6,16,1,8,6,15},{6,8,0,11,2,6,4},{2,11,5,7,12,10,4},{9,14,3,4,14,11,4},{12,7,9,9,0,6,10},{0,16,7,16,15,4,16}};
 for(size_t from=0;from<density.size();++from) {
  if(density[from]==0)continue;std::vector<double>w(membership.size());
  for(size_t i=0;i<w.size();++i)w[i]=prob[from][membership[i]]/density[membership[i]];
  ChromvarAliasSampler sampler(w);
  for(size_t p=0;p<w.size();++p)if(membership[p]==from)
   for(auto expected_draw:expected[p])CHECK_EQ(sampler.draw(rng),expected_draw);
 }
 for(double value:std::vector<double>{0.828942130552605,0.356721999356523,0.410635125823319,0.573475898941979})CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_chromvar_alias_R_fixture_101) {
 DoubletFinderRng rng(1);
 const std::vector<int> membership={3,6,2,5,1,4,0,3,6,2,5,1,4,0,3,6,2};
 const std::vector<double> density={2,2,3,3,2,2,3};
 const std::vector<std::vector<double>> prob={{1,0.606530659712633,0.135335283236613,0.0111089965382423,0.000335462627902512,3.72665317207867e-06,1.52299797447126e-08},{0.606530659712633,1,0.606530659712633,0.135335283236613,0.0111089965382423,0.000335462627902512,3.72665317207867e-06},{0.135335283236613,0.606530659712633,1,0.606530659712633,0.135335283236613,0.0111089965382423,0.000335462627902512},{0.0111089965382423,0.135335283236613,0.606530659712633,1,0.606530659712633,0.135335283236613,0.0111089965382423},{0.000335462627902512,0.0111089965382423,0.135335283236613,0.606530659712633,1,0.606530659712633,0.135335283236613},{3.72665317207867e-06,0.000335462627902512,0.0111089965382423,0.135335283236613,0.606530659712633,1,0.606530659712633},{1.52299797447126e-08,3.72665317207867e-06,0.000335462627902512,0.0111089965382423,0.135335283236613,0.606530659712633,1}};
 const std::vector<std::vector<int64_t>> expected={{9,12,5,0,4,16,16},{3,10,8,10,15,1,1},{14,14,11,9,11,16,14},{3,3,12,12,12,12,12},{13,11,6,4,6,4,4},{0,14,0,5,8,15,5},{4,4,6,6,13,6,16},{5,12,11,14,7,14,0},{3,15,8,1,10,1,12},{11,7,16,12,11,7,11},{1,10,5,5,5,10,10},{13,11,2,4,2,0,6},{12,5,5,7,12,12,5},{11,6,13,13,13,11,4},{5,11,4,12,13,16,5},{10,10,15,15,12,1,10},{13,9,9,13,0,11,12}};
 for(size_t from=0;from<density.size();++from) {
  if(density[from]==0)continue;std::vector<double>w(membership.size());
  for(size_t i=0;i<w.size();++i)w[i]=prob[from][membership[i]]/density[membership[i]];
  ChromvarAliasSampler sampler(w);
  for(size_t p=0;p<w.size();++p)if(membership[p]==from)
   for(auto expected_draw:expected[p])CHECK_EQ(sampler.draw(rng),expected_draw);
 }
 for(double value:std::vector<double>{0.640101045137271,0.991838620044291,0.495593577856198,0.484349524369463})CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_chromvar_alias_R_fixture_107) {
 DoubletFinderRng rng(42);
 const std::vector<int> membership={3,6,2,5,1,4,0,3,6,2,5,1,4,0,3,6,2};
 const std::vector<double> density={2,2,3,3,2,2,3};
 const std::vector<std::vector<double>> prob={{1,0.606530659712633,0.135335283236613,0.0111089965382423,0.000335462627902512,3.72665317207867e-06,1.52299797447126e-08},{0.606530659712633,1,0.606530659712633,0.135335283236613,0.0111089965382423,0.000335462627902512,3.72665317207867e-06},{0.135335283236613,0.606530659712633,1,0.606530659712633,0.135335283236613,0.0111089965382423,0.000335462627902512},{0.0111089965382423,0.135335283236613,0.606530659712633,1,0.606530659712633,0.135335283236613,0.0111089965382423},{0.000335462627902512,0.0111089965382423,0.135335283236613,0.606530659712633,1,0.606530659712633,0.135335283236613},{3.72665317207867e-06,0.000335462627902512,0.0111089965382423,0.135335283236613,0.606530659712633,1,0.606530659712633},{1.52299797447126e-08,3.72665317207867e-06,0.000335462627902512,0.0111089965382423,0.135335283236613,0.606530659712633,1}};
 const std::vector<std::vector<int64_t>> expected={{12,5,0,14,7,0,2},{12,10,1,3,3,10,1},{7,14,9,7,11,2,0},{5,10,1,1,1,5,8},{11,4,16,13,11,4,4},{0,12,3,8,3,12,0},{6,6,4,6,6,11,6},{9,2,4,12,9,5,2},{1,12,12,8,15,10,3},{14,0,16,4,9,6,7},{0,1,3,15,3,3,3},{2,4,16,13,11,2,4},{12,10,0,10,12,12,3},{2,11,4,11,6,6,4},{9,5,3,14,14,9,4},{8,10,8,8,0,10,10},{0,4,7,16,4,9,4}};
 for(size_t from=0;from<density.size();++from) {
  if(density[from]==0)continue;std::vector<double>w(membership.size());
  for(size_t i=0;i<w.size();++i)w[i]=prob[from][membership[i]]/density[membership[i]];
  ChromvarAliasSampler sampler(w);
  for(size_t p=0;p<w.size();++p)if(membership[p]==from)
   for(auto expected_draw:expected[p])CHECK_EQ(sampler.draw(rng),expected_draw);
 }
 for(double value:std::vector<double>{0.828942130552605,0.356721999356523,0.410635125823319,0.573475898941979})CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_chromvar_alias_R_fixture_111) {
 DoubletFinderRng rng(1);
 const std::vector<int> membership={3,6,2,5,1,4,0,3,6,2,5,1,4,0,3,6,2};
 const std::vector<double> density={2,2,3,3,2,2,3};
 const std::vector<std::vector<double>> prob={{1,0.000240369476419514,3.338237795365e-15,2.67863696180808e-33,1.2418498224782e-58,3.32646483550491e-91,5.14820022241201e-131},{0.000240369476419514,1,0.000240369476419514,3.338237795365e-15,2.67863696180808e-33,1.2418498224782e-58,3.32646483550491e-91},{3.338237795365e-15,0.000240369476419514,1,0.000240369476419514,3.338237795365e-15,2.67863696180808e-33,1.2418498224782e-58},{2.67863696180808e-33,3.338237795365e-15,0.000240369476419514,1,0.000240369476419514,3.338237795365e-15,2.67863696180808e-33},{1.2418498224782e-58,2.67863696180808e-33,3.338237795365e-15,0.000240369476419514,1,0.000240369476419514,3.338237795365e-15},{3.32646483550491e-91,1.2418498224782e-58,2.67863696180808e-33,3.338237795365e-15,0.000240369476419514,1,0.000240369476419514},{5.14820022241201e-131,3.32646483550491e-91,1.2418498224782e-58,2.67863696180808e-33,3.338237795365e-15,0.000240369476419514,1}};
 const std::vector<std::vector<int64_t>> expected={{7,7,14,7,14,14,14},{1,8,8,8,15,1,8},{2,16,9,9,9,16,2},{3,3,3,10,10,10,10},{4,11,4,4,11,4,4},{5,5,5,5,12,5,5},{13,6,6,6,13,6,6},{14,7,7,7,0,14,0},{15,15,8,1,8,1,1},{9,2,16,2,9,2,11},{10,3,3,3,3,10,10},{11,11,11,4,11,11,11},{12,5,5,12,12,12,5},{6,6,13,13,13,6,6},{14,7,14,7,0,14,0},{8,8,15,15,1,1,8},{2,9,9,2,16,9,2}};
 for(size_t from=0;from<density.size();++from) {
  if(density[from]==0)continue;std::vector<double>w(membership.size());
  for(size_t i=0;i<w.size();++i)w[i]=prob[from][membership[i]]/density[membership[i]];
  ChromvarAliasSampler sampler(w);
  for(size_t p=0;p<w.size();++p)if(membership[p]==from)
   for(auto expected_draw:expected[p])CHECK_EQ(sampler.draw(rng),expected_draw);
 }
 for(double value:std::vector<double>{0.640101045137271,0.991838620044291,0.495593577856198,0.484349524369463})CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_chromvar_alias_R_fixture_117) {
 DoubletFinderRng rng(42);
 const std::vector<int> membership={3,6,2,5,1,4,0,3,6,2,5,1,4,0,3,6,2};
 const std::vector<double> density={2,2,3,3,2,2,3};
 const std::vector<std::vector<double>> prob={{1,0.000240369476419514,3.338237795365e-15,2.67863696180808e-33,1.2418498224782e-58,3.32646483550491e-91,5.14820022241201e-131},{0.000240369476419514,1,0.000240369476419514,3.338237795365e-15,2.67863696180808e-33,1.2418498224782e-58,3.32646483550491e-91},{3.338237795365e-15,0.000240369476419514,1,0.000240369476419514,3.338237795365e-15,2.67863696180808e-33,1.2418498224782e-58},{2.67863696180808e-33,3.338237795365e-15,0.000240369476419514,1,0.000240369476419514,3.338237795365e-15,2.67863696180808e-33},{1.2418498224782e-58,2.67863696180808e-33,3.338237795365e-15,0.000240369476419514,1,0.000240369476419514,3.338237795365e-15},{3.32646483550491e-91,1.2418498224782e-58,2.67863696180808e-33,3.338237795365e-15,0.000240369476419514,1,0.000240369476419514},{5.14820022241201e-131,3.32646483550491e-91,1.2418498224782e-58,2.67863696180808e-33,3.338237795365e-15,0.000240369476419514,1}};
 const std::vector<std::vector<int64_t>> expected={{7,14,14,7,0,0,0},{1,8,8,15,15,8,1},{9,2,2,2,9,9,16},{3,3,3,10,10,10,3},{11,4,4,11,11,4,4},{12,12,12,12,12,12,12},{6,6,13,6,6,13,6},{7,14,14,7,7,0,0},{1,1,1,8,15,8,1},{2,16,16,2,9,9,9},{10,3,3,3,3,10,10},{11,4,4,11,11,11,4},{12,12,12,5,12,12,5},{13,6,6,13,6,6,13},{7,14,14,14,14,7,14},{1,8,8,8,15,8,8},{16,16,9,16,2,9,16}};
 for(size_t from=0;from<density.size();++from) {
  if(density[from]==0)continue;std::vector<double>w(membership.size());
  for(size_t i=0;i<w.size();++i)w[i]=prob[from][membership[i]]/density[membership[i]];
  ChromvarAliasSampler sampler(w);
  for(size_t p=0;p<w.size();++p)if(membership[p]==from)
   for(auto expected_draw:expected[p])CHECK_EQ(sampler.draw(rng),expected_draw);
 }
 for(double value:std::vector<double>{0.828942130552605,0.356721999356523,0.410635125823319,0.573475898941979})CHECK_NEAR(rng.uniform(),value,6e-16);
}
TEST(regulatory_complete_small_chromvar_R) {
 std::vector<Triplet> ct,mt;std::vector<double>gc;
 for(int p=1;p<=137;++p){gc.push_back(((p*13)%71+15)/100.);
  for(int c=1;c<=19;++c){int v=((p*7+c*11+p*c)%23)*(p%7+1);if(v)ct.push_back({c-1,p-1,float(v)});}
  for(int m=1;m<=5;++m)if((p*m+p%3)%(m+3)==0)mt.push_back({p-1,m-1,1});}
 auto counts=csr_from_triplets(19,137,std::move(ct));auto matches=csr_from_triplets(137,5,std::move(mt));
 BackgroundOptions o;o.draw="chromvar";
 {
 o.seed=0;auto bg=background_peaks(counts,gc,o);
 uint64_t hash=1469598103934665603ull;for(auto v:bg.values){hash^=uint64_t(v);hash*=1099511628211ull;}
 CHECK_EQ(hash,2543965840506044585ull);
 }
 {
 o.seed=1;auto bg=background_peaks(counts,gc,o);
 uint64_t hash=1469598103934665603ull;for(auto v:bg.values){hash^=uint64_t(v);hash*=1099511628211ull;}
 CHECK_EQ(hash,16765405156751557121ull);
 auto cv=chromvar(counts,matches,bg,1);
 const std::vector<double> expected_deviations={0.000664532873391743,0.0139626593628205,0.0190849260685852,-0.0277643721808316,-0.009765832772388,-0.0208549325495811,0.0502085511532339,-0.00858539078682776,0.0194249205684201,-0.0530340830245188,-0.0246261146243813,-0.112933870666927,-0.0172084255478662,0.0450171865619973,-0.0280043667224593,-0.00243500737794783,-0.00143451020832658,0.115933685359619,-0.322917098472084,0.134496663955679,-0.04756319605159,-0.0763951865820844,0.0828916001327687,-0.294939639582337,0.00693874595501197,0.0377370040778516,-0.0160432021285889,-0.149129275066689,0.113006112280668,0.0181051497201844,-0.00377814162870719,-0.0277804794347834,-0.0272464612652573,0.10456291963413,-0.0893803647041104,0.0128541177361782,0.0948342947036318,-0.00842665096343784,-0.0203534075155771,-0.0415449256300035,0.0247647853323838,-0.0495232512779402,-0.0156305365056994,0.076456552546079,0.0571247140291281,0.00231854937369162,-0.0791142843942094,-0.0646958998658752,0.213655861760935,-0.00072412424368426,0.0550633220922019,-0.0475353856920093,0.144123997146715,-0.0881436029870367,0.0448197520220653,-0.0121152430417181,-0.0159801772804623,-0.0756332451080677,-0.0879017195978376,-0.0575225171078657,0.0165728018566663,-0.00259674807670571,0.105669010711808,-0.0888483248209207,0.0711814332749232,0.0222707801467931,0.00238627071053475,-0.0110350492529993,0.117804009430062,-0.0336265869967295,-0.0568087520516313,0.117852522527523,-0.0792684797819184,0.101562418282571,-0.104133727031233,-0.00413832768877857,-0.0103809753402686,-0.00613531342624954,0.0154885934454406,0.00423957164223715,0.0214479027810875,-0.0985164077850924,-0.0788658663527182,0.155244494615209,0.0503164543228863,0.0359789596121099,-0.0200022056260827,0.0262265528365522,0.105876271924921,0.109165915841437,-0.0575259984043358,0.284682241086841,0.0474658988223981,-0.141610814706875,-0.0828385373469973};
 for(size_t i=0;i<expected_deviations.size();++i)CHECK_NEAR(cv.deviations.values[i],expected_deviations[i],3e-12);
 const std::vector<double> expected_z={0.0146259231171578,0.306513606658275,0.422737089445451,-0.474154743713112,-0.147849276735239,-0.280106771973494,0.702134490919517,-0.128822178127929,0.155825577561382,-0.460954337880141,-0.257113243887346,-1.18898335682204,-0.158963289076399,0.297062235730707,-0.167566756188466,-0.02690897241653,-0.0148573709697741,1.08506570279984,-2.76182071076346,0.813910143085337,-0.561737293706601,-0.811264990522873,0.933823206525278,-2.95354387306702,0.0519190019377014,0.425711595122758,-0.167184324743949,-1.39796095742622,0.9423681893007,0.130118972361287,-0.0373746303267523,-0.255191738842437,-0.221938136172329,0.955635475948074,-0.62966606665245,0.20692176188229,1.40818112882527,-0.0994456728831122,-0.186777190926322,-0.568274733182362,0.327800372121278,-0.707125134830655,-0.165989661125142,0.659578330375752,0.569628866254079,0.0279656741106985,-1.05444790625073,-0.712682015689273,1.69456227621958,-0.00612132264772917,0.458853507051871,-0.366802537796958,1.13739152582729,-0.651644872969265,0.253884279746832,-0.104127663752805,-0.146456736297287,-0.646855681618427,-0.655208132085437,-0.392756860787458,0.19402949962393,-0.0315183028653665,1.16376573130606,-0.702144134435698,0.519640124765627,0.288649105276712,0.0307757214471846,-0.115104491229279,0.855708296370473,-0.281925701635516,-0.699045992606467,1.26295638427347,-0.893073752726215,1.12525874421475,-0.897172566915438,-0.383185495214174,-0.711755887036932,-0.450663951454879,0.774465298298029,0.337272161906413,0.333819085183169,-1.12850030963147,-0.892287138149296,1.40080970869402,0.364673544112629,0.296866450045448,-0.188665481823672,0.211569817346043,0.768272707767731,0.790947179538623,-0.787071023526047,2.64780718667623,0.538298090523082,-1.13083789332043,-0.716590545272397};
 for(size_t i=0;i<expected_z.size();++i)CHECK_NEAR(cv.z.values[i],expected_z[i],3e-12);
 }
 {
 o.seed=11;auto bg=background_peaks(counts,gc,o);
 uint64_t hash=1469598103934665603ull;for(auto v:bg.values){hash^=uint64_t(v);hash*=1099511628211ull;}
 CHECK_EQ(hash,12025005480288579682ull);
 }
 {
 o.seed=12345;auto bg=background_peaks(counts,gc,o);
 uint64_t hash=1469598103934665603ull;for(auto v:bg.values){hash^=uint64_t(v);hash*=1099511628211ull;}
 CHECK_EQ(hash,4047627043533847582ull);
 }
 {
 o.seed=17;auto bg=background_peaks(counts,gc,o);
 uint64_t hash=1469598103934665603ull;for(auto v:bg.values){hash^=uint64_t(v);hash*=1099511628211ull;}
 CHECK_EQ(hash,9240165139198666863ull);
 }
 {
 o.seed=2;auto bg=background_peaks(counts,gc,o);
 uint64_t hash=1469598103934665603ull;for(auto v:bg.values){hash^=uint64_t(v);hash*=1099511628211ull;}
 CHECK_EQ(hash,10589425091665851785ull);
 }
 {
 o.seed=2147483647;auto bg=background_peaks(counts,gc,o);
 uint64_t hash=1469598103934665603ull;for(auto v:bg.values){hash^=uint64_t(v);hash*=1099511628211ull;}
 CHECK_EQ(hash,14036158147437712855ull);
 }
 {
 o.seed=3;auto bg=background_peaks(counts,gc,o);
 uint64_t hash=1469598103934665603ull;for(auto v:bg.values){hash^=uint64_t(v);hash*=1099511628211ull;}
 CHECK_EQ(hash,1498518935488624747ull);
 }
 {
 o.seed=4;auto bg=background_peaks(counts,gc,o);
 uint64_t hash=1469598103934665603ull;for(auto v:bg.values){hash^=uint64_t(v);hash*=1099511628211ull;}
 CHECK_EQ(hash,18235381130414286439ull);
 }
 {
 o.seed=42;auto bg=background_peaks(counts,gc,o);
 uint64_t hash=1469598103934665603ull;for(auto v:bg.values){hash^=uint64_t(v);hash*=1099511628211ull;}
 CHECK_EQ(hash,15801128662572581573ull);
 }
}
