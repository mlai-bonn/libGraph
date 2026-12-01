// Tests of the ChoPS extensions of Hops (HopsPlan.h, HopsRootDistribution.h, HopsReweighting.h, HopsCertificate.h,
// HopsDiagnostics.h and their integration into Hops.h): plans and their validation, weights of arbitrary embeddings
// under arbitrary plans, root distributions, the fixed-count i.i.d. scheme, Rao-Blackwellised re-weighting, the
// certificate V_pi and the stopping rule, diagnostics and the pilot plan ranking. The statistical validation against
// exact sampling laws on many hosts lives outside the suite (see the ChoPS repository, README "Validation").

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "libGraphHops.h"
#include "Hops/HopsCertificate.h"
#include "test_utils.h"

namespace {

using ld = long double;

GraphStruct Make(const std::string& name, INDEX n, const std::vector<std::pair<NodeId, NodeId>>& edges, const Labels& labels = {}) {
    GraphStruct g(name, n, labels);
    for (const auto& [u, v] : edges) g.AddEdge(u, v);
    return g;
}

GraphStruct Clique(INDEX k) {
    GraphStruct g("K" + std::to_string(k), k);
    for (NodeId i = 0; i < k; ++i) for (NodeId j = i + 1; j < k; ++j) g.AddEdge(i, j);
    return g;
}

GraphStruct Star(INDEX k) {
    GraphStruct g("S" + std::to_string(k), k);
    for (NodeId i = 1; i < k; ++i) g.AddEdge(0, i);
    return g;
}

/// hub 0 joined to t disjoint copies of K_s (the windmill W_{s+1,t})
GraphStruct Windmill(INDEX s, INDEX t) {
    GraphStruct g("windmill", 1 + s * t);
    for (NodeId b = 0; b < t; ++b) {
        for (NodeId i = 0; i < s; ++i) {
            const NodeId u = 1 + s * b + i;
            g.AddEdge(0, u);
            for (NodeId j = i + 1; j < s; ++j) g.AddEdge(u, 1 + s * b + j);
        }
    }
    return g;
}

GraphStruct RandomGraph(INDEX n, double p, UInt64 seed) {
    std::mt19937_64 gen(seed);
    std::bernoulli_distribution coin(p);
    GraphStruct g("er", n);
    for (NodeId i = 0; i < n; ++i) for (NodeId j = i + 1; j < n; ++j) if (coin(gen)) g.AddEdge(i, j);
    return g;
}

GraphData<GraphStruct> Data(GraphStruct g) {
    GraphData<GraphStruct> data;
    data.add(std::move(g));
    return data;
}

RunParameters Iid(UInt64 n, int seed = 1, int threads = 2) {
    RunParameters p;
    p.print = false;
    p.thread_num = threads;
    p.seed = seed;
    p.iid_iterations = n;
    p.iid_chunk_size = 1000;
    return p;
}

RunParameters Fast(int m, int seed = 1, int threads = 2) {
    RunParameters p;
    p.print = false;
    p.thread_num = threads;
    p.seed = seed;
    p.iteration_per_node = {m};
    return p;
}

ld FF(ld a, INDEX c) { return hops_plan::FallingFactorial(a, c); }

/// Independent exact law of the sampler (unlabelled): every embedding phi with its probability
/// q(phi(r)) prod_blocks 1/ff(a, c), a = free neighbours by explicit sets.
struct Outcome { std::vector<NodeId> phi; ld prob; };
std::vector<Outcome> ExactLaw(const GraphStruct& G, const GraphStruct& H, const DGraphStruct& tree, const std::function<ld(NodeId)>& q) {
    const INDEX k = H.nodes();
    const NodeId root = hops_plan::TreeRoot(tree);
    std::vector<std::vector<NodeId>> children(k);
    for (NodeId u = 0; u < k; ++u) for (NodeId v : tree.get_neighbors(u)) children[u].push_back(v);
    std::vector<NodeId> order{root};
    for (size_t i = 0; i < order.size(); ++i) for (NodeId c : children[order[i]]) order.push_back(c);
    std::vector<Outcome> out;
    std::vector<NodeId> img(k, hops_plan::no_node);
    std::set<NodeId> used;
    std::function<void(size_t, size_t, ld)> rec = [&](size_t pos, size_t placed, ld prob) {
        while (pos < order.size() && children[order[pos]].empty()) ++pos;
        if (pos == order.size()) {
            for (NodeId u = 0; u < k; ++u) for (NodeId w : H.get_neighbors(u)) if (!G.IsEdge(img[u], img[w])) return;
            out.push_back({img, prob});
            return;
        }
        const NodeId u = order[pos];
        std::set<NodeId> U;
        for (size_t j = 0; j < placed; ++j) U.insert(img[order[j]]);
        ld a = 0;
        for (NodeId y : G.get_neighbors(img[u])) if (!U.count(y)) a += 1;
        const auto& kids = children[u];
        if (a < (ld) kids.size()) return;
        const ld f = FF(a, kids.size());
        std::function<void(size_t)> assign = [&](size_t j) {
            if (j == kids.size()) { rec(pos + 1, placed + kids.size(), prob / f); return; }
            for (NodeId y : G.get_neighbors(img[u])) {
                if (U.count(y) || used.count(y)) continue;
                img[kids[j]] = y; used.insert(y);
                assign(j + 1);
                used.erase(y); img[kids[j]] = hops_plan::no_node;
            }
        };
        assign(0);
    };
    for (NodeId v = 0; v < G.nodes(); ++v) {
        if (!(q(v) > 0)) continue;
        img.assign(k, hops_plan::no_node); used = {v}; img[root] = v;
        rec(0, 1, q(v));
    }
    return out;
}

ld Embeddings(const GraphStruct& G, const GraphStruct& H) {
    const INDEX k = H.nodes();
    std::vector<NodeId> img(k);
    std::vector<char> used(G.nodes(), 0);
    ld count = 0;
    std::function<void(INDEX)> ext = [&](INDEX i) {
        if (i == k) { count += 1; return; }
        for (NodeId v = 0; v < G.nodes(); ++v) {
            if (used[v]) continue;
            bool ok = true;
            for (NodeId w : H.get_neighbors(i)) if (w < i && !G.IsEdge(v, img[w])) ok = false;
            if (!ok) continue;
            used[v] = 1; img[i] = v; ext(i + 1); used[v] = 0;
        }
    };
    ext(0);
    return count;
}

} // namespace

// ---------------------------------------------------------------- plans

TEST(ChoPSPlans, EveryPlanTypeIsAValidOutArborescence) {
    const std::vector<GraphStruct> patterns = {Clique(5), Star(5), Make("paw", 4, {{0, 1}, {1, 2}, {0, 2}, {2, 3}}),
                                               Make("house", 5, {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 4}, {1, 4}}),
                                               Make("c6", 6, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}})};
    for (const auto& H : patterns) {
        for (auto type : {PLAN_TYPE::DEFAULT, PLAN_TYPE::LEAF_ROOT, PLAN_TYPE::DFS, PLAN_TYPE::RANDOM_TREE}) {
            const DGraphStruct tree = hops_plan::BuildPlanTree(H, type, hops_plan::no_node, 3);
            EXPECT_EQ(hops_plan::ValidatePlanTree(H, tree), "") << H.GetName() << " " << hops_options::ToString(type);
            EXPECT_TRUE(hops_detail::IsOutArborescence(tree));
            const hops_plan::Plan plan(H, tree);
            std::vector<NodeId> order = plan.order;
            EXPECT_EQ(hops_plan::ValidatePlanOrder(tree, order), "");
        }
    }
    // the star has no Hamiltonian path; K5, the house and C6 have one
    EXPECT_THROW(hops_plan::BuildPlanTree(Star(4), PLAN_TYPE::HAMILTONIAN_PATH), std::invalid_argument);
    const DGraphStruct path = hops_plan::BuildPlanTree(Clique(5), PLAN_TYPE::HAMILTONIAN_PATH);
    for (NodeId u = 0; u < 5; ++u) EXPECT_LE(path.get_neighbors(u).size(), 1u);
    // leaf root of a star is a leaf, default root the centre
    EXPECT_EQ(hops_plan::Plan(Star(5), hops_plan::BuildPlanTree(Star(5), PLAN_TYPE::LEAF_ROOT)).root, 1u);
    EXPECT_EQ(hops_plan::Plan(Star(5), hops_plan::BuildPlanTree(Star(5), PLAN_TYPE::DEFAULT)).root, 0u);
    // random trees are reproducible and vary with the seed
    const GraphStruct k5 = Clique(5);
    EXPECT_TRUE(hops_plan::RandomSpanningTree(k5, hops_plan::no_node, 7) == hops_plan::RandomSpanningTree(k5, hops_plan::no_node, 7));
    std::set<std::string> distinct;
    for (UInt64 s = 0; s < 30; ++s) {
        const DGraphStruct t = hops_plan::RandomSpanningTree(k5, 0, s);
        std::string key;
        for (NodeId u = 0; u < 5; ++u) for (NodeId v : t.get_neighbors(u)) key += std::to_string(u) + ">" + std::to_string(v) + " ";
        distinct.insert(key);
    }
    EXPECT_GT(distinct.size(), 5u);
}

TEST(ChoPSPlans, InvalidTreesAreRejected) {
    const GraphStruct H = Clique(4);
    DGraphStruct wrongDirection("t", 4);
    wrongDirection.AddEdge(1, 0); wrongDirection.AddEdge(1, 2); wrongDirection.AddEdge(3, 2);
    EXPECT_NE(hops_plan::ValidatePlanTree(H, wrongDirection), "");
    DGraphStruct notAnEdge("t", 4);
    const GraphStruct path = Make("p4", 4, {{0, 1}, {1, 2}, {2, 3}});
    notAnEdge.AddEdge(0, 1); notAnEdge.AddEdge(0, 2); notAnEdge.AddEdge(0, 3);
    EXPECT_NE(hops_plan::ValidatePlanTree(path, notAnEdge), "");
    DGraphStruct cycle("t", 4); // root 0 alone, 1 -> 2 -> 3 -> 1
    cycle.AddEdge(1, 2); cycle.AddEdge(2, 3); cycle.AddEdge(3, 1);
    EXPECT_NE(hops_plan::ValidatePlanTree(H, cycle), "");
    DGraphStruct ok("t", 4);
    ok.AddEdge(2, 0); ok.AddEdge(2, 1); ok.AddEdge(1, 3);
    EXPECT_EQ(hops_plan::ValidatePlanTree(H, ok), "");
    EXPECT_NE(hops_plan::ValidatePlanOrder(ok, {2, 3, 1, 0}), ""); // 3 before its parent 1
    EXPECT_EQ(hops_plan::ValidatePlanOrder(ok, {2, 1, 3, 0}), "");
    // Hops rejects an invalid candidate plan
    Hops hops(Data(Clique(6)));
    GraphStruct pattern = Clique(4);
    RunParameters p = Fast(5);
    p.candidate_plans = {cycle};
    EXPECT_THROW(hops.Run(0, pattern, p), std::invalid_argument);
}

TEST(ChoPSPlans, WeightIsTheInverseSamplingProbabilityForEveryPlan) {
    // w_pi(phi) of the library == 1 / P(phi) of an independent enumeration, for every embedding, plan and root law
    const GraphStruct G = RandomGraph(11, 0.5, 5);
    const std::vector<GraphStruct> patterns = {Make("paw", 4, {{0, 1}, {1, 2}, {0, 2}, {2, 3}}), Clique(4), Star(4),
                                               Make("c4", 4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}})};
    int checked = 0;
    for (const auto& H : patterns) {
        for (auto type : {PLAN_TYPE::DEFAULT, PLAN_TYPE::LEAF_ROOT, PLAN_TYPE::DFS, PLAN_TYPE::RANDOM_TREE}) {
            const DGraphStruct tree = hops_plan::BuildPlanTree(H, type, hops_plan::no_node, 11);
            const hops_plan::Plan plan(H, tree);
            const Nodes R = hops_plan::RootCandidates(G, H, plan.root, LABEL_TYPE::UNLABELED);
            std::vector<ld> weights;
            for (NodeId v : R) weights.push_back(plan.RootBlockWeight(G, v));
            for (auto law : {ROOT_DISTRIBUTION::UNIFORM, ROOT_DISTRIBUTION::DEGREE, ROOT_DISTRIBUTION::MIXTURE}) {
                const hops_root::RootSampler roots(R, weights, law, G.nodes());
                const hops_reweighting::Component component{&plan, &roots, 1};
                const auto law_ = ExactLaw(G, H, tree, [&](NodeId v) { return roots.IsCandidate(v) && std::find(R.begin(), R.end(), v) != R.end() ? roots.Probability(v) : 0.0L; });
                ASSERT_EQ((ld) law_.size(), Embeddings(G, H));
                hops_plan::ImageAdjacency img;
                for (const auto& o : law_) {
                    img.Build(G, o.phi.data(), H.nodes(), &H);
                    EXPECT_NEAR((double) (component.Weight(img, nullptr, G) * o.prob), 1.0, 1e-12);
                    ++checked;
                }
            }
        }
    }
    EXPECT_GT(checked, 1000);
}

TEST(ChoPSPlans, PlansChangeTheVarianceButNotTheMean) {
    // Theorem "root and spanning tree" (b): for stars the leaf root is never worse; on K_n every plan is exact
    const GraphStruct G = RandomGraph(30, 0.4, 2);
    Hops hops(Data(G));
    GraphStruct star = Star(4);
    const ld truth = Embeddings(G, star);
    RunParameters centre = Iid(200000, 3), leaf = Iid(200000, 4);
    leaf.plan = PLAN_TYPE::LEAF_ROOT;
    hops.Run(0, star, centre);
    const auto c = hops.hopsEvaluation;
    hops.Run(0, star, leaf);
    const auto l = hops.hopsEvaluation;
    EXPECT_NEAR((double) c.hopsEstimation, (double) truth, 5 * (double) c.diagnostics.standardError + 1e-9);
    EXPECT_NEAR((double) l.hopsEstimation, (double) truth, 5 * (double) l.diagnostics.standardError + 1e-9);
    EXPECT_NE(c.plan, l.plan);
    // K_n: zero variance for every plan
    Hops complete(Data(Clique(9)));
    GraphStruct paw = Make("paw", 4, {{0, 1}, {1, 2}, {0, 2}, {2, 3}});
    for (auto type : {PLAN_TYPE::DEFAULT, PLAN_TYPE::LEAF_ROOT, PLAN_TYPE::DFS, PLAN_TYPE::HAMILTONIAN_PATH, PLAN_TYPE::RANDOM_TREE}) {
        RunParameters p = Fast(50);
        p.plan = type;
        complete.Run(0, paw, p);
        EXPECT_NEAR((double) complete.hopsEvaluation.hopsEstimation, 9.0 * 8 * 7 * 6, 1e-4);
        EXPECT_LT((double) complete.hopsEvaluation.diagnostics.relativeVariance, 1e-12);
    }
}

// ---------------------------------------------------------------- root distributions and the i.i.d. scheme

TEST(ChoPSRoots, AliasTableFollowsTheWeights) {
    const Nodes candidates = {3, 5, 8, 9};
    const std::vector<ld> weights = {1, 2, 3, 4};
    const hops_root::RootSampler roots(candidates, weights, ROOT_DISTRIBUTION::DEGREE, 10);
    std::mt19937_64 gen(1);
    std::map<NodeId, int> count;
    const int N = 400000;
    for (int i = 0; i < N; ++i) ++count[roots.Draw(gen)];
    for (size_t i = 0; i < candidates.size(); ++i) {
        const double p = (double) weights[i] / 10.0;
        EXPECT_NEAR(count[candidates[i]] / (double) N, p, 5 * std::sqrt(p * (1 - p) / N));
        EXPECT_NEAR((double) roots.InverseProbability(candidates[i]), 1 / p, 1e-12);
    }
    EXPECT_FALSE(roots.IsCandidate(4));
    const hops_root::RootSampler mixture(candidates, weights, ROOT_DISTRIBUTION::MIXTURE, 10);
    EXPECT_NEAR((double) mixture.Probability(9), 0.5 * 0.25 + 0.5 * 0.4, 1e-15);
    // UNIFORM draws exactly like the plain sampler
    const hops_root::RootSampler uniform(candidates, {}, ROOT_DISTRIBUTION::UNIFORM, 10);
    std::mt19937_64 a(5), b(5);
    for (int i = 0; i < 100; ++i) EXPECT_EQ(uniform.Draw(a), candidates[std::uniform_int_distribution<NodeId>(0, 3)(b)]);
}

TEST(ChoPSRoots, StarsRootedAtTheCentreAreExactUnderTheDegreeRoot) {
    // Proposition "root proposals" (c): q ~ d^(c(r)) gives X == Z for the star rooted at its centre
    for (UInt64 seed : {1, 2, 3}) {
        GraphStruct G = RandomGraph(40, 0.2, seed);
        G.AddEdge(0, 1); // ensure some degree heterogeneity
        Hops hops(Data(G));
        for (INDEX k : {3, 4, 5}) {
            GraphStruct star = Star(k);
            const ld truth = Embeddings(G, star);
            RunParameters p = Iid(3000, (int) seed);
            p.root_distribution = ROOT_DISTRIBUTION::DEGREE;
            hops.Run(0, star, p);
            EXPECT_NEAR((double) (hops.hopsEvaluation.hopsEstimation / truth), 1.0, 1e-7) << k;
            EXPECT_LT((double) hops.hopsEvaluation.diagnostics.relativeVariance, 1e-15) << k;
            EXPECT_EQ(hops.hopsEvaluation.hopsZeroIterations, 0u);
            // the uniform root is not exact on this host
            hops.Run(0, star, Iid(3000, (int) seed));
            EXPECT_GT((double) hops.hopsEvaluation.diagnostics.relativeVariance, 1e-3);
        }
    }
}

TEST(ChoPSRoots, NonUniformRootsAreUnbiased) {
    const GraphStruct G = RandomGraph(25, 0.3, 9);
    Hops hops(Data(G));
    std::vector<GraphStruct> patterns = {Clique(3), Make("p4", 4, {{0, 1}, {1, 2}, {2, 3}}), Make("paw", 4, {{0, 1}, {1, 2}, {0, 2}, {2, 3}})};
    for (auto& H : patterns) {
        const ld truth = Embeddings(G, H);
        for (auto law : {ROOT_DISTRIBUTION::DEGREE, ROOT_DISTRIBUTION::MIXTURE}) {
            RunParameters p = Iid(300000, 7);
            p.root_distribution = law;
            hops.Run(0, H, p);
            const auto& e = hops.hopsEvaluation;
            EXPECT_NEAR((double) e.hopsEstimation, (double) truth, 5 * (double) e.diagnostics.standardError) << H.GetName();
        }
    }
}

TEST(ChoPSRoots, InvalidCombinationsThrow) {
    Hops hops(Data(Clique(6)));
    GraphStruct H = Clique(3);
    RunParameters fast = Fast(10);
    fast.root_distribution = ROOT_DISTRIBUTION::DEGREE;
    EXPECT_THROW(hops.Run(0, H, fast), std::invalid_argument); // FastRun stratifies over the roots
    RunParameters hist = Iid(100);
    hist.root_distribution = ROOT_DISTRIBUTION::MIXTURE;
    hist.single_number = false;
    EXPECT_THROW(hops.Run(0, H, hist), std::invalid_argument);
    RunParameters both = Iid(100);
    both.runtime = {0.1};
    EXPECT_THROW(hops.Run(0, H, both), std::invalid_argument);
    GraphStruct path = Make("p3", 3, {{0, 1}, {1, 2}});
    RunParameters clique = Iid(100);
    clique.reweighting = REWEIGHTING::CLIQUE;
    EXPECT_THROW(hops.Run(0, path, clique), std::invalid_argument);
}

TEST(ChoPSIid, ResultsDoNotDependOnTheThreadsAndChunksAreRecorded) {
    const GraphStruct G = RandomGraph(60, 0.15, 4);
    Hops hops(Data(G));
    GraphStruct H = Make("paw", 4, {{0, 1}, {1, 2}, {0, 2}, {2, 3}});
    RunParameters p = Iid(54321, 3, 1);
    p.record_chunk_sums = true;
    hops.Run(0, H, p);
    const Evaluation one = hops.hopsEvaluation;
    p.thread_num = 4;
    hops.Run(0, H, p);
    const Evaluation four = hops.hopsEvaluation;
    EXPECT_EQ(one.hopsIterations, 54321u);
    EXPECT_EQ(one.hopsZeroIterations, four.hopsZeroIterations);
    EXPECT_NEAR((double) (one.hopsEstimation / four.hopsEstimation), 1.0, 1e-15);
    ASSERT_EQ(one.chunkSums.size(), 55u);
    EXPECT_EQ(one.chunkSums, four.chunkSums); // every chunk is the same sample block
    const ld total = std::accumulate(one.chunkSums.begin(), one.chunkSums.end(), 0.0L);
    EXPECT_NEAR((double) (total / 54321 / one.hopsEstimation), 1.0, 1e-12);
    // an offset continues the chunk sequence
    p.iid_iterations = 2000;
    p.iid_first_chunk = 1;
    hops.Run(0, H, p);
    EXPECT_EQ(hops.hopsEvaluation.chunkSums[0], one.chunkSums[1]);
}

// ---------------------------------------------------------------- re-weighting

TEST(ChoPSReweighting, AutomorphismGroups) {
    EXPECT_EQ(hops_reweighting::PatternAutomorphisms(Clique(4)).Order(), 24u);
    EXPECT_EQ(hops_reweighting::PatternAutomorphisms(Star(5)).Order(), 24u);
    EXPECT_EQ(hops_reweighting::PatternAutomorphisms(Make("c5", 5, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0}})).Order(), 10u);
    EXPECT_EQ(hops_reweighting::PatternAutomorphisms(Make("paw", 4, {{0, 1}, {1, 2}, {0, 2}, {2, 3}})).Order(), 2u);
    // labels break symmetry
    const GraphStruct labelled = Make("c4", 4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}}, {1, 2, 1, 2});
    EXPECT_EQ(hops_reweighting::PatternAutomorphisms(labelled, true).Order(), 4u);
    EXPECT_EQ(hops_reweighting::PatternAutomorphisms(labelled, false).Order(), 8u);
    // a cap gives a stabiliser subgroup: closed under composition and inverses
    const auto group = hops_reweighting::PatternAutomorphisms(Clique(5), false, 10);
    EXPECT_FALSE(group.full);
    EXPECT_LE(group.Order(), 10u);
    EXPECT_EQ(group.Order(), 6u); // Stab(0, 1) in S_5 = S_3
    std::set<std::vector<NodeId>> elements(group.elements.begin(), group.elements.end());
    for (const auto& g : group.elements) {
        for (const auto& h : group.elements) {
            std::vector<NodeId> gh(5);
            for (NodeId u = 0; u < 5; ++u) gh[u] = g[h[u]];
            EXPECT_TRUE(elements.count(gh));
        }
    }
    std::vector<NodeId> identity(5);
    std::iota(identity.begin(), identity.end(), 0);
    EXPECT_EQ(group.elements.front(), identity);
}

TEST(ChoPSReweighting, CliqueClosedFormEqualsTheOrbitSum) {
    const GraphStruct G = Windmill(3, 5);
    GraphStruct H = Clique(4);
    const DGraphStruct star = hops_plan::BuildPlanTree(H, PLAN_TYPE::DEFAULT);
    const hops_plan::Plan plan(H, star);
    const Nodes R = hops_plan::RootCandidates(G, H, plan.root, LABEL_TYPE::UNLABELED);
    const hops_root::RootSampler roots(R, {}, ROOT_DISTRIBUTION::UNIFORM, G.nodes());
    const hops_reweighting::Component c{&plan, &roots, 1};
    const hops_reweighting::Reweighting orbits(REWEIGHTING::ORBITS, {c}, hops_reweighting::PatternAutomorphisms(H), H, false);
    const hops_reweighting::Reweighting clique(REWEIGHTING::CLIQUE, {c}, {}, H, false);
    const std::vector<NodeId> phi = {0, 1, 2, 3}; // hub + one block
    hops_plan::ImageAdjacency img;
    img.Build(G, phi.data(), 4, &H);
    EXPECT_NEAR((double) (orbits.Value(img, G) / clique.CliqueValue(G, phi.data())), 1.0, 1e-15);
    // closed form of the paper: k |R| / sum_x 1 / d(x)^(k-1)
    const ld n = (ld) G.nodes();
    const ld expected = 4 * n / (1 / FF(n - 1, 3) + 3 / FF(3, 3));
    EXPECT_NEAR((double) (clique.CliqueValue(G, phi.data()) / expected), 1.0, 1e-15);
}

TEST(ChoPSReweighting, WindmillSeparation) {
    // Theorem "harmonic-mean law": K_k with the star plan on the windmill W_{k,t}: rho = Theta(n^(k-1)) for the plain
    // estimator, rho_RB <= 1/(n-1); X_RB is constant on accepted samples
    for (INDEX k : {3, 4}) {
        const INDEX t = 8;
        const GraphStruct G = Windmill(k - 1, t);
        const ld n = (ld) G.nodes();
        Hops hops(Data(G));
        GraphStruct H = Clique(k);
        ld kf = 1;
        for (INDEX i = 2; i <= k; ++i) kf *= i;
        const ld mu = kf * t;
        for (auto rw : {REWEIGHTING::CLIQUE, REWEIGHTING::ORBITS}) {
            RunParameters p = Iid(400000, 5);
            p.reweighting = rw;
            p.diagnostics = true;
            hops.Run(0, H, p);
            const auto& e = hops.hopsEvaluation;
            const ld cstar = k * n / (1 / FF(n - 1, k - 1) + (k - 1) / (kf / k));
            const ld rhoRB = cstar / mu - 1;
            EXPECT_LE((double) rhoRB, (double) (1 / (n - 1)));
            EXPECT_NEAR((double) e.rbDiagnostics.relativeVariance, (double) rhoRB, 0.02 * (double) rhoRB + 1e-3);
            EXPECT_NEAR((double) e.rbEstimation, (double) mu, 5 * (double) std::sqrt(rhoRB * mu * mu / 400000));
            // exact plain S from the closed form of the paper (eq. windmill-star)
            const ld S = t * (kf / k) * (n * FF(n - 1, k - 1) + (k - 1) * n * (kf / k));
            EXPECT_GT((double) (S / (mu * mu) - 1), (double) (n / 10)); // Theta(n^(k-1)), far above rho_RB
        }
    }
}

TEST(ChoPSReweighting, PlainEstimateIsUnchangedAndReweightingIsUnbiased) {
    const GraphStruct G = RandomGraph(30, 0.3, 21);
    Hops hops(Data(G));
    std::vector<GraphStruct> patterns = {Make("diamond", 4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 2}}), Make("c4", 4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}}), Clique(4)};
    for (auto& H : patterns) {
        const ld truth = Embeddings(G, H);
        // one thread: the roots are summed in a fixed order, so the plain estimate must be the same bit for bit
        hops.Run(0, H, Fast(400, 3, 1));
        const ld plain = hops.hopsEvaluation.hopsEstimation;
        RunParameters p = Fast(400, 3, 1);
        p.reweighting = REWEIGHTING::ORBITS;
        hops.Run(0, H, p);
        EXPECT_EQ(hops.hopsEvaluation.hopsEstimation, plain) << H.GetName(); // same samples, same plain estimate
        // several threads: same samples, but schedule(dynamic) and the reduction change the order of the summation
        p.thread_num = 2;
        hops.Run(0, H, p);
        const auto& e = hops.hopsEvaluation;
        EXPECT_NEAR((double) (e.hopsEstimation / plain), 1.0, 1e-12) << H.GetName();
        EXPECT_NEAR((double) e.rbEstimation, (double) truth, 5 * (double) e.rbDiagnostics.stratifiedStandardError + 1e-9) << H.GetName();
        EXPECT_LE((double) e.rbDiagnostics.pooledVariance, 1.05 * (double) e.diagnostics.pooledVariance) << H.GetName();
    }
}

// ---------------------------------------------------------------- certificate and stopping rule

TEST(ChoPSCertificate, BoundsTheSecondMomentAndMatchesBruteForce) {
    const GraphStruct G = RandomGraph(12, 0.45, 8);
    std::vector<GraphStruct> patterns = {Make("p3", 3, {{0, 1}, {1, 2}}), Clique(3), Make("paw", 4, {{0, 1}, {1, 2}, {0, 2}, {2, 3}})};
    for (auto& H : patterns) {
        for (auto type : {PLAN_TYPE::DEFAULT, PLAN_TYPE::LEAF_ROOT, PLAN_TYPE::DFS}) {
            const DGraphStruct tree = hops_plan::BuildPlanTree(H, type);
            const hops_plan::Plan plan(H, tree);
            const Nodes R = hops_plan::RootCandidates(G, H, plan.root, LABEL_TYPE::UNLABELED);
            const ld nR = (ld) R.size();
            const ld V = hops_certificate::CertificateV(G, plan, R, [nR](NodeId) { return nR; });
            ld S = 0;
            for (const auto& o : ExactLaw(G, H, tree, [&](NodeId v) { return std::find(R.begin(), R.end(), v) != R.end() ? 1 / nR : 0.0L; })) S += 1 / o.prob;
            EXPECT_GE((double) V, (double) S);
            // brute force over the homomorphisms of the tree
            ld brute = 0;
            std::vector<NodeId> h(H.nodes());
            std::function<void(size_t, ld)> rec = [&](size_t i, ld D) {
                if (i == plan.order.size()) { brute += D; return; }
                const NodeId u = plan.order[i];
                INDEX c = 0;
                for (NodeId x = 0; x < H.nodes(); ++x) c += plan.parent[x] == u;
                for (NodeId v : G.get_neighbors(h[plan.parent[u]])) { h[u] = v; rec(i + 1, D * FF((ld) G.degree(v) - 1, c)); }
            };
            for (NodeId v : R) { h[plan.root] = v; rec(1, nR * FF((ld) G.degree(v), plan.rootChildren)); }
            EXPECT_NEAR((double) (V / brute), 1.0, 1e-15);
        }
    }
}

TEST(ChoPSCertificate, StoppingRule) {
    // deterministic samples: stops in the first round with h <= eps (mu - h) and returns mu
    const auto constant = [](UInt64, UInt64 count) { return std::vector<ld>(count, 10.0L * 8); }; // b0 = 8 samples of 10
    const auto r = hops_certificate::DoublingMedianOfMeans(constant, 100, 0.1, 0.05, 8);
    EXPECT_TRUE(r.stopped);
    EXPECT_NEAR((double) r.estimate, 10.0, 1e-12);
    EXPECT_LE((double) r.halfWidth, 0.1 * (10 - (double) r.halfWidth) + 1e-12);
    // Bernoulli samples X in {0, 50} with mean 5, V = E[X^2] = 250: the guarantee holds in >= 1 - delta of the runs
    int failures = 0;
    const int runs = 200;
    for (int run = 0; run < runs; ++run) {
        std::mt19937_64 gen(run);
        const auto draw = [&gen](UInt64, UInt64 count) {
            std::vector<ld> sums(count, 0);
            for (auto& s : sums) for (int i = 0; i < 4; ++i) s += std::bernoulli_distribution(0.1)(gen) ? 50 : 0;
            return sums;
        };
        const auto res = hops_certificate::DoublingMedianOfMeans(draw, 250, 0.25, 0.1, 4);
        ASSERT_TRUE(res.stopped);
        failures += std::fabs((double) res.estimate - 5) > 0.25 * 5;
    }
    EXPECT_LE(failures, runs / 10);
}

// ---------------------------------------------------------------- diagnostics and plan ranking

TEST(ChoPSDiagnostics, AcceptanceStratificationAndTail) {
    // a star pattern rooted at its centre: FastRun is exact (stratified variance 0) while the pooled variance is not
    const GraphStruct G = RandomGraph(30, 0.2, 31);
    Hops hops(Data(G));
    GraphStruct star = Star(3);
    RunParameters p = Fast(20, 2);
    p.diagnostics = true;
    hops.Run(0, star, p);
    const auto& e = hops.hopsEvaluation;
    EXPECT_NEAR((double) e.hopsEstimation, (double) Embeddings(G, star), 1e-6 * (double) e.hopsEstimation);
    // the within-root variances are 0 up to the rounding of sum x^2 - (sum x)^2 / M, so their root is about
    // sqrt(machine epsilon) of the estimate and not 0
    EXPECT_NEAR((double) e.diagnostics.stratifiedStandardError, 0.0, 1e-9 * (double) e.hopsEstimation);
    EXPECT_GT((double) e.diagnostics.pooledVariance, 0.0);
    EXPECT_NEAR((double) (e.diagnostics.pooledVariance / e.hopsStd), 1.0, 1e-12);
    EXPECT_EQ(e.diagnostics.acceptanceRate, (ld) (e.hopsIterations - e.hopsZeroIterations) / (ld) e.hopsIterations);
    EXPECT_NEAR((double) e.diagnostics.weightDispersion, (double) (e.diagnostics.acceptanceRate * (e.diagnostics.relativeVariance + 1)), 1e-12);
    ASSERT_FALSE(e.topWeights.empty());
    EXPECT_LE(e.topWeights.size(), 5u);
    EXPECT_EQ(e.diagnostics.maxWeight, e.topWeights.front().first);
    for (size_t i = 1; i < e.topWeights.size(); ++i) EXPECT_GT(e.topWeights[i - 1].first, e.topWeights[i].first);
    EXPECT_GT((double) e.diagnostics.topWeightsShare, (double) e.diagnostics.maxWeightShare);
    // M = 1: no within-root variance
    hops.Run(0, star, Fast(1));
    EXPECT_TRUE(std::isnan((double) hops.hopsEvaluation.diagnostics.stratifiedStandardError));
    // the tail tracker merges exactly
    hops_diagnostics::TailTracker a(3), b(3), all(3);
    for (ld x : {5, 1, 7, 7, 2}) { a.Add(x); all.Add(x); }
    for (ld x : {7, 9, 1, 3}) { b.Add(x); all.Add(x); }
    a.Merge(b);
    EXPECT_EQ(a.top, all.top);
    EXPECT_EQ(a.top.front(), (std::pair<ld, UInt64>{9, 1}));
    EXPECT_EQ(a.top[1], (std::pair<ld, UInt64>{7, 3}));
}

TEST(ChoPSDiagnostics, ExtraColumnsOnlyOnRequest) {
    const std::string out = libgraph_test::OutDir("ChoPS_ext_columns");
    Hops hops(Data(Clique(6)), out);
    GraphStruct H = Clique(3);
    RunParameters p = Fast(5);
    p.save = true;
    hops.Run(0, H, p);
    p.diagnostics = true;
    hops.Run(0, H, p);
    std::ifstream plain(out + "K6.hops"), extended(out + "K6_1.hops");
    std::string h1, h2;
    std::getline(plain, h1);
    std::getline(extended, h2);
    EXPECT_EQ(h1.find("AcceptanceRate"), std::string::npos);
    EXPECT_NE(h2.find("AcceptanceRate"), std::string::npos);
    EXPECT_EQ(h2.rfind(h1, 0), 0u); // the old columns come first, unchanged
}

TEST(ChoPSRanking, PilotEstimatesTheSecondMomentOfEveryPlan) {
    // triangle on the windmill W_{3,t}: S_star = 2t [n (n-1)(n-2) + 4n], S_path = 3 n (n-1)^2 (closed forms of the paper)
    const INDEX t = 10;
    const GraphStruct G = Windmill(2, t);
    const ld n = (ld) G.nodes();
    Hops hops(Data(G));
    GraphStruct H = Clique(3);
    RunParameters p = Iid(400000, 9);
    p.candidate_plans = {hops_plan::BuildPlanTree(H, PLAN_TYPE::DEFAULT), hops_plan::BuildPlanTree(H, PLAN_TYPE::HAMILTONIAN_PATH)};
    p.plan = PLAN_TYPE::HAMILTONIAN_PATH; // pilot: the path plan
    hops.Run(0, H, p);
    const auto& e = hops.hopsEvaluation;
    ASSERT_EQ(e.planSecondMoments.size(), 2u);
    const ld Sstar = 2 * t * (n * (n - 1) * (n - 2) + 4 * n), Spath = 3 * n * (n - 1) * (n - 1);
    EXPECT_NEAR((double) e.planSecondMoments[0], (double) Sstar, 5 * (double) e.planSecondMomentErrors[0]);
    EXPECT_NEAR((double) e.planSecondMoments[1], (double) Spath, 5 * (double) e.planSecondMomentErrors[1]);
    EXPECT_EQ(e.bestPlan, 1);
}

TEST(ChoPSCertificate, CertifiedRunOnHops) {
    const GraphStruct G = RandomGraph(40, 0.3, 77);
    Hops hops(Data(G));
    GraphStruct H = Clique(3);
    const ld truth = Embeddings(G, H);
    RunParameters base;
    base.thread_num = 2;
    base.seed = 4;
    long double V = 0;
    const auto r = hops_certificate::CertifiedRun(hops, 0, H, base, 0.2, 0.1, 64, V);
    ASSERT_TRUE(r.stopped);
    EXPECT_GT((double) V, 0.0);
    EXPECT_NEAR((double) r.estimate, (double) truth, 0.2 * (double) truth);
    EXPECT_LE((double) r.halfWidth, 0.2 * (double) (r.estimate - r.halfWidth) + 1e-9);
    // V >= S: the certificate is never below the second moment estimated from a long run
    RunParameters p = Iid(200000, 5);
    hops.Run(0, H, p);
    const auto& e = hops.hopsEvaluation;
    EXPECT_GE((double) V, (double) (e.diagnostics.pooledVariance + e.hopsEstimation * e.hopsEstimation) * 0.9);
}
