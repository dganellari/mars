// Multi-rank gates for SFC node ownership and element-star completion (mars_sfc_ownership.hpp).
//
// Host-only + MPI: runs the same owner function, per-element destinations and sparse exchange as the GPU sync,
// on cornerstone's CPU domain with a structured hex cube laid out like ElementDomain lays out elements (element
// position = corner with the smallest node key, h = local edge length). The property checked is the one assembly
// needs: every rank holds all elements that touch the nodes it owns, and every node has exactly one owner.
//
// Run with several rank counts; 1 rank exercises almost nothing:
//   mpirun -np 4 ./mars_sfc_ownership_host_mpi_test

#include <gtest/gtest.h>

#include <array>
#include <map>
#include <set>
#include <tuple>
#include <vector>

#include "cstone/domain/domain.hpp"
#include "mars_env.hpp"
// Path-relative on purpose, see mars_ghost_registry_host_mpi.cpp
#include "../../unstructured/mars_sfc_ownership.hpp"

using namespace mars;

namespace
{

template<class KeyType, class RealType>
struct StarResult
{
    long ownedNodes      = 0; // nodes owned by this rank
    long incompleteStars = 0; // owned nodes missing an incident element
    int maxOwnerDistance = 0; // cells from an owned node to the nearest element assigned to its owner
    std::vector<KeyType> ownedKeys;
};

// n[0] x n[1] x n[2] hexes on the box L; each rank checks the element star of every node it owns
template<class KeyType, class RealType>
StarResult<KeyType, RealType>
runMesh(std::array<int, 3> n, std::array<RealType, 3> L, RealType hScale, bool complete)
{
    int rank = 0, numRanks = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &numRanks);

    const RealType d[3] = {L[0] / n[0], L[1] / n[1], L[2] / n[2]};
    // padded like ElementDomain's bounding box
    cstone::Box<RealType> meshBox(-0.05 * L[0], 1.05 * L[0], -0.05 * L[1], 1.05 * L[1], -0.05 * L[2], 1.05 * L[2]);

    auto nodeKey = [&](int i, int j, int k)
    { return KeyType(cstone::sfc3D<cstone::SfcKind<KeyType>>(i * d[0], j * d[1], k * d[2], meshBox)); };

    std::map<KeyType, std::array<int, 3>> nodeIndex;
    for (int i = 0; i <= n[0]; ++i)
        for (int j = 0; j <= n[1]; ++j)
            for (int k = 0; k <= n[2]; ++k)
                nodeIndex[nodeKey(i, j, k)] = {i, j, k};
    EXPECT_EQ(nodeIndex.size(), size_t(n[0] + 1) * (n[1] + 1) * (n[2] + 1)) << "node keys not unique";

    std::vector<RealType> x, y, z, h;
    std::array<std::vector<KeyType>, 8> conn;
    for (int e = rank; e < n[0] * n[1] * n[2]; e += numRanks)
    {
        int i = e / (n[1] * n[2]), j = (e / n[2]) % n[1], k = e % n[2];
        KeyType minKey = std::numeric_limits<KeyType>::max();
        int rep        = 0;
        for (int c = 0; c < 8; ++c)
        {
            KeyType key = nodeKey(i + (c & 1), j + ((c >> 1) & 1), k + ((c >> 2) & 1));
            conn[c].push_back(key);
            if (key < minKey) { minKey = key, rep = c; }
        }
        x.push_back((i + (rep & 1)) * d[0]);
        y.push_back((j + ((rep >> 1) & 1)) * d[1]);
        z.push_back((k + ((rep >> 2) & 1)) * d[2]);
        h.push_back(hScale * std::min({d[0], d[1], d[2]}));
    }

    cstone::Domain<KeyType, RealType> domain(cstone::execution::cpu, rank, numRanks, 64, 8, 0.5, MPI_COMM_WORLD, meshBox);
    std::vector<KeyType> keys(x.size());
    std::vector<RealType> s1, s2, s3;
    std::vector<KeyType> k1, k2, k3, order;
    auto props   = std::tie(conn[0], conn[1], conn[2], conn[3], conn[4], conn[5], conn[6], conn[7]);
    auto scratch = std::tie(s1, s2, s3, k1, k2, k3, order);
    domain.sync(keys, x, y, z, h, props, scratch);

    std::vector<KeyType> bounds(numRanks + 1);
    for (int r = 0; r <= numRanks; ++r)
    {
        bounds[r] = domain.assignment()[r];
    }
    SfcNodeOwner<KeyType, RealType> owner{meshBox, domain.box(), bounds.data(), numRanks};

    if (complete)
    {
        auto ranges = flattenHaloSendRanges(domain.outgoingHaloIndices(), numRanks);
        HaloSendRanges sent{ranges.rankOffsets.data(), ranges.start.data(), ranges.end.data()};

        std::vector<std::pair<int, KeyType>> pushes;
        for (size_t e = domain.startIndex(); e < domain.endIndex(); ++e)
        {
            KeyType corners[8];
            for (int c = 0; c < 8; ++c)
            {
                corners[c] = conn[c][e];
            }
            int dests[8];
            int numDests = missingStarRanks<8>(corners, cstone::LocalIndex(e), owner, sent, rank, dests);
            for (int i = 0; i < numDests; ++i)
            {
                pushes.emplace_back(dests[i], keys[e]);
            }
        }
        std::sort(pushes.begin(), pushes.end());

        std::vector<int> dests, counts;
        std::vector<KeyType> sendKeys;
        for (auto [dest, key] : pushes)
        {
            if (dests.empty() || dests.back() != dest)
            {
                dests.push_back(dest);
                counts.push_back(0);
            }
            counts.back()++;
            sendKeys.push_back(key);
        }

        int any = !pushes.empty();
        MPI_Allreduce(MPI_IN_PLACE, &any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if (any)
        {
            std::vector<KeyType> haloKeys;
            sparseExchange<KeyType>(dests, counts, sendKeys.data(), haloKeys, 0x5354, MPI_COMM_WORLD);
            domain.addHalos(haloKeys, keys, x, y, z, h, props, scratch);
        }
    }
    domain.exchangeHalos(props, s1, s2);

    // element star size of every node present on this rank
    std::map<KeyType, int> star;
    for (size_t e = 0; e < x.size(); ++e)
    {
        for (int c = 0; c < 8; ++c)
        {
            star[conn[c][e]]++;
        }
    }

    // cells assigned to this rank, from each element's first corner
    std::set<std::array<int, 3>> assigned;
    for (size_t e = domain.startIndex(); e < domain.endIndex(); ++e)
    {
        assigned.insert(nodeIndex.at(conn[0][e]));
    }

    StarResult<KeyType, RealType> result;
    for (auto [key, count] : star)
    {
        if (owner(key) != rank) { continue; }
        auto [i, j, k]    = nodeIndex.at(key);
        auto side         = [](int a, int m) { return (a > 0) + (a < m); };
        int expectedCount = side(i, n[0]) * side(j, n[1]) * side(k, n[2]);
        result.ownedNodes++;
        result.ownedKeys.push_back(key);
        result.incompleteStars += count != expectedCount;
        EXPECT_LE(count, expectedCount) << "element counted twice at node " << key;

        // Chebyshev distance in cells to the nearest assigned cell; 0 = the node touches one
        int distance = -1;
        for (int r = 0; distance < 0 && r <= n[0] + n[1] + n[2]; ++r)
            for (int a = i - 1 - r; a <= i + r && distance < 0; ++a)
                for (int b = j - 1 - r; b <= j + r && distance < 0; ++b)
                    for (int c = k - 1 - r; c <= k + r && distance < 0; ++c)
                        if (assigned.count({a, b, c})) { distance = r; }
        result.maxOwnerDistance = std::max(result.maxOwnerDistance, distance);
    }
    return result;
}

template<class KeyType>
std::vector<KeyType> gatherAll(const std::vector<KeyType>& local)
{
    int numRanks = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &numRanks);
    int count = int(local.size());
    std::vector<int> counts(numRanks), displs(numRanks + 1, 0);
    MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    for (int r = 0; r < numRanks; ++r)
    {
        displs[r + 1] = displs[r] + counts[r];
    }
    std::vector<KeyType> all(displs.back());
    MPI_Allgatherv(local.data(), count, ::MpiType<KeyType>{}, all.data(), counts.data(), displs.data(),
                   ::MpiType<KeyType>{}, MPI_COMM_WORLD);
    return all;
}

template<class KeyType, class RealType>
StarResult<KeyType, RealType> checkCompleteStars(std::array<int, 3> n, std::array<RealType, 3> L, RealType hScale)
{
    auto result = runMesh<KeyType, RealType>(n, L, hScale, true);
    EXPECT_EQ(result.incompleteStars, 0);

    // every node owned by exactly one rank, and that rank holds it
    auto all = gatherAll(result.ownedKeys);
    std::sort(all.begin(), all.end());
    EXPECT_EQ(std::adjacent_find(all.begin(), all.end()), all.end()) << "node owned twice";
    EXPECT_EQ(all.size(), size_t(n[0] + 1) * (n[1] + 1) * (n[2] + 1)) << "node without owner";
    return result;
}

template<class KeyType, class RealType>
void checkCompleteStars(int n, RealType hScale)
{
    checkCompleteStars<KeyType, RealType>({n, n, n}, {2.0, 1.0, 1.5}, hScale);
}

} // namespace

TEST(SfcOwnership, mappedCentresKeepPhysicalNodeKeys)
{
    using Key = uint64_t;
    using Curve = cstone::SfcKind<Key>;
    constexpr int bins = line_sfc::bins;
    double table[3 * line_sfc::stride]{};
    cstone::Box<double> physical(0, 1, 0, 1, 0, 1);
    cstone::Box<double> mapped(0, 1, 0, 1, 0, 1);

    // x^2 moves a vertex at x=5/8 into the lower half of the partition box.
    for (int axis = 0; axis < 3; ++axis)
    {
        auto* map = table + axis * line_sfc::stride;
        map[1] = bins;
        for (int i = 0; i <= bins; ++i)
        {
            const double u = double(i) / bins;
            map[i + 2] = axis == 0 ? u * u : u;
        }
    }
    EXPECT_EQ(line_sfc::project(table, 0, -0.25), 0.);
    EXPECT_EQ(line_sfc::project(table, 0, 1.25), 1.);
    EXPECT_GT(line_sfc::weight(0., 0., 1., false), 0.);

    // One rank per octant makes the expected owner independent of rounding at the finest level.
    Key bounds[9];
    for (int i = 0; i <= 8; ++i) bounds[i] = Key(i) * cstone::nodeRange<Key>(1);
    SfcNodeOwner<Key, double> original{physical, mapped, bounds, 8};
    SfcNodeOwner<Key, double> rescaled{physical, mapped, bounds, 8, table};
    const Key vertex = cstone::sfc3D<Curve>(0.625, 0.25, 0.25, physical);
    const Key projected = cstone::sfc3D<Curve>(0.625 * 0.625, 0.25, 0.25, mapped);
    EXPECT_EQ(original(vertex), int(vertex / bounds[1]));
    EXPECT_EQ(rescaled(vertex), int(projected / bounds[1]));
    EXPECT_NE(original(vertex), rescaled(vertex));
}

TEST(SfcOwnership, completeStarsDefaultReach)
{
    checkCompleteStars<uint64_t, double>(12, 1.0);
    checkCompleteStars<unsigned, float>(12, 1.0);
}

// A reach far below the element size leaves most seam stars to the completion
TEST(SfcOwnership, completeStarsShortReach)
{
    checkCompleteStars<uint64_t, double>(12, 0.05);
    checkCompleteStars<unsigned, float>(12, 0.05);
}

// One cell through z, as in a planar channel. With a key box normalized per axis, the two node layers sit at opposite
// ends of the curve and nodes got owners tens of cells away from their elements (cornerstone before mixed-dimension
// keys). Owners must stay next to their elements.
TEST(SfcOwnership, thinLayerOwnersAreLocal)
{
    auto result   = checkCompleteStars<uint64_t, double>({160, 16, 1}, {10.0, 1.0, 0.06}, 1.0);
    int distance  = result.maxOwnerDistance;
    MPI_Allreduce(MPI_IN_PLACE, &distance, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    EXPECT_LE(distance, 2) << "a node is owned " << distance << " cells away from its owner's elements";
}

// Negative control: the distance search alone does not complete the stars at short reach, so the gates above test
// the completion and not the search
TEST(SfcOwnership, searchAloneLeavesStarsIncomplete)
{
    int numRanks = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &numRanks);
    if (numRanks == 1) { GTEST_SKIP() << "no seams on one rank"; }

    auto result     = runMesh<uint64_t, double>({12, 12, 12}, {2.0, 1.0, 1.5}, 0.05, false);
    long incomplete = result.incompleteStars;
    MPI_Allreduce(MPI_IN_PLACE, &incomplete, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    EXPECT_GT(incomplete, 0);
}

int main(int argc, char** argv)
{
    mars::Env env(argc, argv);
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
