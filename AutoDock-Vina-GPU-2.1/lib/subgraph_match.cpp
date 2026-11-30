#include "subgraph_match.h"

#include <queue>
#include <stdexcept>

void query_graph::build_adjacency() {
	adj.assign(atoms.size(), std::vector<std::pair<int, int> >());
	for (sz bi = 0; bi < bonds.size(); ++bi) {
		const query_bond& b = bonds[bi];
		adj[b.a].push_back(std::make_pair(b.b, (int)bi));
		adj[b.b].push_back(std::make_pair(b.a, (int)bi));
	}
}

query_graph query_graph_from_mol2(const mol2_molecule& scaffold) {
	query_graph q;
	q.atoms.resize(scaffold.atoms.size());
	for (sz i = 0; i < scaffold.atoms.size(); ++i)
		q.atoms[i].element = scaffold.atoms[i].element;
	q.bonds.resize(scaffold.bonds.size());
	for (sz i = 0; i < scaffold.bonds.size(); ++i) {
		q.bonds[i].a = scaffold.bonds[i].a;
		q.bonds[i].b = scaffold.bonds[i].b;
		q.bonds[i].order = scaffold.bonds[i].order;
		q.bonds[i].aromatic = scaffold.bonds[i].aromatic;
	}
	q.build_adjacency();
	return q;
}

static bool element_matches(const std::string& query_elem, const std::string& target_elem) {
	if (query_elem.empty() || query_elem == "*")
		return true;
	return query_elem == target_elem;
}

// Whether a strict-mode query bond is compatible with the mapped target bond.
// Aromatic dominates: if either side is aromatic, both must be; otherwise the plain
// integer orders must agree.
static bool bond_compatible_strict(const query_bond& qb, const mol2_bond& tb) {
	if (qb.aromatic || tb.aromatic)
		return qb.aromatic == tb.aromatic;
	return qb.order == tb.order;
}

// Whether a SMARTS bond predicate matches the mapped target bond. A target "am"
// (amide) bond has order 1 and is not aromatic, so it counts as single. An "ar"
// bond has aromatic == true.
static bool bond_pred_matches(bond_pred bpred, const mol2_bond& tb) {
	switch (bpred) {
		case BPRED_ANY:                 return true;
		case BPRED_SINGLE:              return !tb.aromatic && tb.order == 1;
		case BPRED_DOUBLE:              return !tb.aromatic && tb.order == 2;
		case BPRED_TRIPLE:              return !tb.aromatic && tb.order == 3;
		case BPRED_AROMATIC:            return tb.aromatic;
		case BPRED_SINGLE_OR_AROMATIC:  return tb.aromatic || tb.order == 1;
		default:                        return true; // BOND_PRED_NONE: existence already checked
	}
}

// Precomputed per-atom properties of the TARGET, needed only by SMARTS predicates
// (aromatic-flag, ring-membership, formal charge). Computed once per match call.
struct target_props {
	std::vector<char> aromatic; // atom lies in an aromatic bond or has a ".ar" Sybyl type
	std::vector<char> in_ring;  // atom is incident to a ring (non-bridge) bond
	std::vector<int>  charge;   // formal charge (mol2 rarely encodes it; defaults to 0)
};

// Ring perception (SSSR-style, sufficient for the [R]/[r] "in a ring" predicate):
// a bond lies in a cycle iff its endpoints stay connected after the bond is removed.
// An atom is "in a ring" iff any incident bond lies in a cycle. Molecules here are
// small, so the per-bond connectivity test is inexpensive.
static bool bond_in_cycle(const mol2_molecule& m, int bond_index) {
	const mol2_bond& rb = m.bonds[bond_index];
	std::vector<char> seen(m.atoms.size(), 0);
	std::queue<int> bfs;
	bfs.push(rb.a);
	seen[rb.a] = 1;
	while (!bfs.empty()) {
		int u = bfs.front();
		bfs.pop();
		if (u == rb.b)
			return true; // reached the other endpoint without using the removed bond
		for (sz e = 0; e < m.adj[u].size(); ++e) {
			if (m.adj[u][e].second == bond_index)
				continue; // skip the removed bond
			int v = m.adj[u][e].first;
			if (!seen[v]) { seen[v] = 1; bfs.push(v); }
		}
	}
	return false;
}

static target_props compute_target_props(const mol2_molecule& t) {
	target_props p;
	p.aromatic.assign(t.atoms.size(), 0);
	p.in_ring.assign(t.atoms.size(), 0);
	p.charge.assign(t.atoms.size(), 0);

	for (sz i = 0; i < t.atoms.size(); ++i)
		if (t.atoms[i].sybyl.find(".ar") != std::string::npos)
			p.aromatic[i] = 1;

	for (sz bi = 0; bi < t.bonds.size(); ++bi) {
		const mol2_bond& b = t.bonds[bi];
		if (b.aromatic) { p.aromatic[b.a] = 1; p.aromatic[b.b] = 1; }
		if (bond_in_cycle(t, (int)bi)) { p.in_ring[b.a] = 1; p.in_ring[b.b] = 1; }
	}
	return p;
}

// Whether a query atom's predicates are satisfied by target atom `ta`.
static bool atom_matches(const query_atom& qa, int ta, const mol2_molecule& t,
                         const target_props& p) {
	if (!element_matches(qa.element, t.atoms[ta].element))
		return false;
	if (qa.arom == AROM_AROMATIC && !p.aromatic[ta])
		return false;
	if (qa.arom == AROM_ALIPHATIC && p.aromatic[ta])
		return false;
	if (qa.ring == RING_REQUIRED && !p.in_ring[ta])
		return false;
	if (qa.charge_set && p.charge[ta] != qa.charge)
		return false;
	// Note: qa.hcount ([nH]) is parsed but not enforced here -- reliable H-count
	// perception is unavailable from a heavy-atom mol2 target, so [nH] matches like [n].
	return true;
}

// Orders query atoms so that (within each connected component) every atom after the
// first has at least one earlier neighbor. This makes candidate pruning effective:
// a new atom's bonds to already-mapped atoms constrain it immediately.
static std::vector<int> connected_match_order(const query_graph& q) {
	int n = (int)q.atoms.size();
	std::vector<int> order;
	order.reserve(n);
	std::vector<char> visited(n, 0);
	for (int start = 0; start < n; ++start) {
		if (visited[start])
			continue;
		std::queue<int> bfs;
		bfs.push(start);
		visited[start] = 1;
		while (!bfs.empty()) {
			int u = bfs.front();
			bfs.pop();
			order.push_back(u);
			for (sz e = 0; e < q.adj[u].size(); ++e) {
				int v = q.adj[u][e].first;
				if (!visited[v]) {
					visited[v] = 1;
					bfs.push(v);
				}
			}
		}
	}
	return order;
}

// Can query atom `qa` map to target atom `ta` given the assignments so far? Shared
// by the full matcher and the partial-match diagnostic so their semantics cannot drift.
static bool feasible_assignment(const query_graph& q, const mol2_molecule& t, match_mode mode,
                                const target_props& props, const std::vector<int>& mapping,
                                const std::vector<char>& used_target, int qa, int ta) {
	if (used_target[ta])
		return false;
	if (!atom_matches(q.atoms[qa], ta, t, props))
		return false;
	// Every already-mapped query neighbor must be bonded to `ta` in the target.
	for (sz e = 0; e < q.adj[qa].size(); ++e) {
		int qn = q.adj[qa][e].first;
		if (mapping[qn] < 0)
			continue;
		int tb = t.bond_between(ta, mapping[qn]);
		if (tb < 0)
			return false;
		const query_bond& qb = q.bonds[q.adj[qa][e].second];
		if (qb.pred != BOND_PRED_NONE) {
			if (!bond_pred_matches(qb.pred, t.bonds[tb]))
				return false;
		} else if (mode == MATCH_STRICT_BONDS &&
		           !bond_compatible_strict(qb, t.bonds[tb])) {
			return false;
		}
	}
	return true;
}

namespace {
	struct matcher {
		const query_graph& q;
		const mol2_molecule& t;
		match_mode mode;
		const target_props& props;
		const std::vector<int>& order;
		std::vector<int>& mapping;      // query atom -> target atom (-1 = unassigned)
		std::vector<char>& used_target; // target atom already used?
		std::vector<std::vector<int> >& results;
		long nodes;
		long node_cap;
		sz   result_cap;

		matcher(const query_graph& q_, const mol2_molecule& t_, match_mode mode_,
		        const target_props& props_, const std::vector<int>& order_,
		        std::vector<int>& mapping_, std::vector<char>& used_target_,
		        std::vector<std::vector<int> >& results_)
			: q(q_), t(t_), mode(mode_), props(props_), order(order_), mapping(mapping_),
			  used_target(used_target_), results(results_),
			  nodes(0), node_cap(5000000), result_cap(4096) {}

		void recurse(sz depth) {
			if (nodes > node_cap || results.size() >= result_cap)
				return;
			if (depth == order.size()) {
				results.push_back(mapping);
				return;
			}
			int qa = order[depth];
			for (sz ta = 0; ta < t.atoms.size(); ++ta) {
				if (!feasible_assignment(q, t, mode, props, mapping, used_target, qa, (int)ta))
					continue;
				++nodes;
				mapping[qa] = (int)ta;
				used_target[ta] = 1;
				recurse(depth + 1);
				mapping[qa] = -1;
				used_target[ta] = 0;
				if (nodes > node_cap || results.size() >= result_cap)
					return;
			}
		}
	};

	// Cheap prefix diagnostic for callers that require an exact full match.
	struct prefix_searcher {
		const query_graph& q;
		const mol2_molecule& t;
		match_mode mode;
		const target_props& props;
		const std::vector<int>& order;
		std::vector<int>& mapping;
		std::vector<char>& used_target;
		sz best;
		long nodes;
		const long cap = 2000000;

		prefix_searcher(const query_graph& q_, const mol2_molecule& t_, match_mode mode_,
		                 const target_props& props_, const std::vector<int>& order_,
		                 std::vector<int>& mapping_, std::vector<char>& used_target_)
			: q(q_), t(t_), mode(mode_), props(props_), order(order_), mapping(mapping_),
			  used_target(used_target_), best(0), nodes(0) {}

		void recurse(sz depth) {
			best = std::max(best, depth);
			if (depth == order.size() || nodes > cap)
				return;
			int qa = order[depth];
			for (sz ta = 0; ta < t.atoms.size(); ++ta) {
				if (!feasible_assignment(q, t, mode, props, mapping, used_target, qa, (int)ta))
					continue;
				++nodes;
				mapping[qa] = (int)ta;
				used_target[ta] = 1;
				recurse(depth + 1);
				mapping[qa] = -1;
				used_target[ta] = 0;
				if (nodes > cap)
					return;
			}
		}
	};

	// Each connected mapping is explored from its smallest mapped query index.
	// At each step the first undecided neighbor is either mapped or excluded.
	// Exclusion allows the search to continue around an incompatible atom.
	struct connected_partial_searcher {
		const query_graph& q;
		const mol2_molecule& t;
		match_mode mode;
		const target_props& props;
		const sz min_atoms;
		std::vector<int> mapping;
		std::vector<char> used_target;
		std::vector<char> excluded;
		std::vector<std::vector<int> > results;
		sz best = 0;
		sz nodes = 0;
		const sz node_cap = 2000000;
		const sz result_cap = 256;

		connected_partial_searcher(const query_graph& query, const mol2_molecule& target,
		                           match_mode match, const target_props& properties, sz minimum)
			: q(query), t(target), mode(match), props(properties), min_atoms(minimum),
			  mapping(q.atoms.size(), -1), used_target(t.atoms.size(), 0),
			  excluded(q.atoms.size(), 0) {}

		sz reachable(int root) const {
			std::vector<char> seen = excluded;
			std::vector<int> pending(1, root);
			seen[root] = 1;
			for (sz i = 0; i < pending.size(); ++i)
				for (const auto& edge : q.adj[pending[i]])
					if (!seen[edge.first]) {
						seen[edge.first] = 1;
						pending.push_back(edge.first);
					}
			return std::min(pending.size(), t.atoms.size());
		}

		void search(int root, sz size) {
			if (++nodes > node_cap)
				throw std::runtime_error("Connected partial-scaffold search exceeded its " +
				                         std::to_string(node_cap) +
				                         "-state limit (best so far: " + std::to_string(best) +
				                         "/" + std::to_string(q.atoms.size()) + " atoms; maximum unproven).");
			const sz bound = reachable(root);
			if (bound < best || (bound == best && (best < min_atoms || results.size() == result_cap)))
				return;

			for (sz qa = root + 1; qa < q.atoms.size(); ++qa) {
				if (excluded[qa] || mapping[qa] >= 0)
					continue;
				int mapped_neighbor = -1;
				for (const auto& edge : q.adj[qa])
					if (mapping[edge.first] >= 0) {
						mapped_neighbor = mapping[edge.first];
						break;
					}
				if (mapped_neighbor < 0)
					continue;

				for (const auto& edge : t.adj[mapped_neighbor]) {
					const int ta = edge.first;
					if (!feasible_assignment(q, t, mode, props, mapping, used_target, qa, ta))
						continue;
					mapping[qa] = ta;
					used_target[ta] = 1;
					search(root, size + 1);
					mapping[qa] = -1;
					used_target[ta] = 0;
				}
				excluded[qa] = 1;
				search(root, size);
				excluded[qa] = 0;
				return;
			}

			if (size > best) {
				best = size;
				results.clear();
			}
			if (size == best && size >= min_atoms && results.size() < result_cap)
				results.push_back(mapping);
		}

		void run() {
			for (sz root = 0; root < q.atoms.size(); ++root) {
				for (sz ta = 0; ta < t.atoms.size(); ++ta) {
					if (!atom_matches(q.atoms[root], ta, t, props))
						continue;
					mapping[root] = ta;
					used_target[ta] = 1;
					search(root, 1);
					mapping[root] = -1;
					used_target[ta] = 0;
				}
				excluded[root] = 1;
			}
		}
	};
}

std::vector<std::vector<int> > find_subgraph_matches(const query_graph& q,
                                                     const mol2_molecule& target,
                                                     match_mode mode) {
	std::vector<std::vector<int> > results;
	if (q.atoms.empty())
		return results;

	target_props props = compute_target_props(target);
	std::vector<int> order = connected_match_order(q);
	std::vector<int> mapping(q.atoms.size(), -1);
	std::vector<char> used_target(target.atoms.size(), 0);

	matcher m(q, target, mode, props, order, mapping, used_target, results);
	m.recurse(0);
	return results;
}

sz max_partial_match(const query_graph& q, const mol2_molecule& target, match_mode mode) {
	if (q.atoms.empty())
		return 0;
	target_props props = compute_target_props(target);
	std::vector<int> order = connected_match_order(q);
	std::vector<int> mapping(q.atoms.size(), -1);
	std::vector<char> used_target(target.atoms.size(), 0);

	prefix_searcher ps(q, target, mode, props, order, mapping, used_target);
	ps.recurse(0);
	return ps.best;
}

std::vector<std::vector<int> > find_partial_subgraph_matches(const query_graph& q,
                                                             const mol2_molecule& target,
                                                             match_mode mode,
                                                             sz min_atoms,
                                                             sz& matched_out) {
	target_props props = compute_target_props(target);
	connected_partial_searcher search(q, target, mode, props, min_atoms);
	search.run();
	matched_out = search.best;
	return std::move(search.results);
}
