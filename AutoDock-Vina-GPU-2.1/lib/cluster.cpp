#include "cluster.h"

#include "mol2.h"
#include "subgraph_match.h"

#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <map>
#include <algorithm>
#include <stdexcept>
#include <sys/stat.h>   // mkdir for --core_dir

// ---------------------------------------------------------------------------
// Graph primitives (ring perception + Bemis-Murcko reduction), all in C++.
// ---------------------------------------------------------------------------

// A bond is a RING bond iff its two endpoints stay connected after the bond is
// removed (there is an alternative path between them). Returns one flag per bond.
static std::vector<bool> compute_ring_bonds(const mol2_molecule& m) {
	std::vector<bool> is_ring_bond(m.bonds.size(), false);
	for (sz bi = 0; bi < m.bonds.size(); ++bi) {
		int a = m.bonds[bi].a, b = m.bonds[bi].b;
		// DFS from a to b over all bonds except bi.
		std::vector<char> vis(m.atoms.size(), 0);
		std::vector<int> stack;
		stack.push_back(a);
		vis[a] = 1;
		bool found = false;
		while (!stack.empty() && !found) {
			int u = stack.back();
			stack.pop_back();
			for (sz k = 0; k < m.adj[u].size(); ++k) {
				int nb = m.adj[u][k].first;
				int eb = m.adj[u][k].second;
				if (eb == (int)bi) continue;   // the removed bond
				if (nb == b) { found = true; break; }
				if (!vis[nb]) { vis[nb] = 1; stack.push_back(nb); }
			}
		}
		is_ring_bond[bi] = found;
	}
	return is_ring_bond;
}

// An atom is a ring atom iff it is incident to at least one ring bond.
static std::vector<bool> ring_atoms_from_bonds(const mol2_molecule& m,
                                               const std::vector<bool>& is_ring_bond) {
	std::vector<bool> is_ring_atom(m.atoms.size(), false);
	for (sz bi = 0; bi < m.bonds.size(); ++bi)
		if (is_ring_bond[bi]) {
			is_ring_atom[m.bonds[bi].a] = true;
			is_ring_atom[m.bonds[bi].b] = true;
		}
	return is_ring_atom;
}

// Returns a copy of `m` with all hydrogens removed (heavy atoms kept in order,
// bonds among them re-indexed, original mol2 atom ids preserved on each atom).
static mol2_molecule heavy_only(const mol2_molecule& m) {
	mol2_molecule out;
	out.mol_name = m.mol_name;
	std::vector<int> remap(m.atoms.size(), -1);
	for (sz i = 0; i < m.atoms.size(); ++i) {
		if (m.atoms[i].element == "H")
			continue;
		remap[i] = (int)out.atoms.size();
		out.atoms.push_back(m.atoms[i]);
	}
	for (sz b = 0; b < m.bonds.size(); ++b) {
		int na = remap[m.bonds[b].a], nb = remap[m.bonds[b].b];
		if (na < 0 || nb < 0) continue;
		mol2_bond nbnd = m.bonds[b];
		nbnd.a = na; nbnd.b = nb;
		out.bonds.push_back(nbnd);
	}
	out.build_adjacency();
	return out;
}

// Bemis-Murcko framework of a heavy-atom molecule: iteratively delete non-ring
// atoms of degree <= 1 until stable. What remains is the ring systems plus the
// linker paths connecting them (a genuine inter-ring linker atom keeps degree >= 2
// and therefore survives; pendant chains and exocyclic groups are pruned away).
// Original mol2 atom ids are carried through on each core atom.
static mol2_molecule murcko_core(const mol2_molecule& heavy) {
	std::vector<bool> is_ring_bond = compute_ring_bonds(heavy);
	std::vector<bool> is_ring = ring_atoms_from_bonds(heavy, is_ring_bond);

	sz n = heavy.atoms.size();
	std::vector<bool> removed(n, false);
	std::vector<int> deg(n, 0);
	for (sz i = 0; i < n; ++i) deg[i] = (int)heavy.adj[i].size();

	bool changed = true;
	while (changed) {
		changed = false;
		for (sz i = 0; i < n; ++i) {
			if (removed[i] || is_ring[i]) continue;
			if (deg[i] <= 1) {
				removed[i] = true;
				changed = true;
				for (sz k = 0; k < heavy.adj[i].size(); ++k) {
					int nb = heavy.adj[i][k].first;
					if (!removed[nb]) deg[nb]--;
				}
			}
		}
	}

	mol2_molecule core;
	core.mol_name = heavy.mol_name;
	std::vector<int> remap(n, -1);
	for (sz i = 0; i < n; ++i) {
		if (removed[i]) continue;
		remap[i] = (int)core.atoms.size();
		core.atoms.push_back(heavy.atoms[i]);
	}
	for (sz b = 0; b < heavy.bonds.size(); ++b) {
		int na = remap[heavy.bonds[b].a], nb = remap[heavy.bonds[b].b];
		if (na < 0 || nb < 0) continue;
		mol2_bond nbnd = heavy.bonds[b];
		nbnd.a = na; nbnd.b = nb;
		core.bonds.push_back(nbnd);
	}
	core.build_adjacency();
	return core;
}

// Number of distinct ring systems in a core = connected components of the subgraph
// induced by ring bonds.
static int ring_system_count(const mol2_molecule& core) {
	std::vector<bool> is_ring_bond = compute_ring_bonds(core);
	std::vector<bool> is_ring = ring_atoms_from_bonds(core, is_ring_bond);
	sz n = core.atoms.size();
	std::vector<char> vis(n, 0);
	int comps = 0;
	for (sz s = 0; s < n; ++s) {
		if (vis[s] || !is_ring[s]) continue;
		++comps;
		std::vector<int> stack; stack.push_back((int)s); vis[s] = 1;
		while (!stack.empty()) {
			int u = stack.back(); stack.pop_back();
			for (sz k = 0; k < core.adj[u].size(); ++k) {
				int eb = core.adj[u][k].second;
				int nb = core.adj[u][k].first;
				if (is_ring_bond[eb] && !vis[nb]) { vis[nb] = 1; stack.push_back(nb); }
			}
		}
	}
	return comps;
}

// A core is RIGID iff it has no rotatable bond: a single (order 1), non-aromatic,
// non-ring bond whose two endpoints are both non-terminal (degree >= 2). Biphenyl's
// central bond, for instance, makes a core non-rigid.
static bool core_is_rigid(const mol2_molecule& core) {
	std::vector<bool> is_ring_bond = compute_ring_bonds(core);
	for (sz b = 0; b < core.bonds.size(); ++b) {
		const mol2_bond& bd = core.bonds[b];
		if (is_ring_bond[b] || bd.aromatic || bd.order != 1) continue;
		if (core.adj[bd.a].size() >= 2 && core.adj[bd.b].size() >= 2)
			return false; // a rotatable linker bond
	}
	return true;
}

// An atom is sp3 (conformationally flexible) iff its Sybyl type ends in ".3"
// (C.3, N.3, O.3, S.3, P.3). Aromatic (.ar), sp2 (.2) and planar (.pl3) atoms are rigid.
static bool is_sp3_atom(const std::string& sybyl) {
	return sybyl.size() >= 2 && sybyl.compare(sybyl.size() - 2, 2, ".3") == 0;
}

// Derives the RIGID sub-core of a Murcko core: the largest CONNECTED component of the
// subgraph induced by NON-sp3 atoms (aromatic / sp2 / planar). This drops flexible sp3
// linker atoms -- chains (e.g. -O-CH2-) and saturated rings (e.g. cyclohexyl) -- whose
// conformation differs between a docked template and its analogs and so defeats a
// coordinate tether. The rigid sub-core is the part that aligns tightly (VS3: residual
// ~0.15 A vs the full core's ~0.97 A), so --tether_reference resolves against it.
// Original mol2 atom ids are preserved. If the result has < min_core atoms or no ring,
// sets fell_back=true and returns the full core unchanged (recorded, never silent).
static mol2_molecule rigid_subcore(const mol2_molecule& core, int min_core, bool& fell_back) {
	fell_back = false;
	sz n = core.atoms.size();
	std::vector<bool> rigid(n, false);
	for (sz i = 0; i < n; ++i) rigid[i] = !is_sp3_atom(core.atoms[i].sybyl);

	// connected components of the rigid-atom subgraph (edges: bonds with both ends rigid)
	std::vector<int> comp(n, -1);
	int ncomp = 0;
	for (sz s = 0; s < n; ++s) {
		if (!rigid[s] || comp[s] >= 0) continue;
		std::vector<int> stack; stack.push_back((int)s); comp[s] = ncomp;
		while (!stack.empty()) {
			int u = stack.back(); stack.pop_back();
			for (sz k = 0; k < core.adj[u].size(); ++k) {
				int nb = core.adj[u][k].first;
				if (rigid[nb] && comp[nb] < 0) { comp[nb] = ncomp; stack.push_back(nb); }
			}
		}
		++ncomp;
	}
	int best = -1, bestsz = 0;
	std::vector<int> csize(ncomp, 0);
	for (sz i = 0; i < n; ++i) if (comp[i] >= 0) csize[comp[i]]++;
	for (int c = 0; c < ncomp; ++c) if (csize[c] > bestsz) { bestsz = csize[c]; best = c; }
	if (best < 0) { fell_back = true; return core; }  // no rigid atoms at all

	mol2_molecule sub;
	sub.mol_name = core.mol_name;
	std::vector<int> remap(n, -1);
	for (sz i = 0; i < n; ++i) {
		if (comp[i] != best) continue;
		remap[i] = (int)sub.atoms.size();
		sub.atoms.push_back(core.atoms[i]);
	}
	for (sz b = 0; b < core.bonds.size(); ++b) {
		int na = remap[core.bonds[b].a], nb = remap[core.bonds[b].b];
		if (na < 0 || nb < 0) continue;
		mol2_bond nbnd = core.bonds[b]; nbnd.a = na; nbnd.b = nb;
		sub.bonds.push_back(nbnd);
	}
	sub.build_adjacency();

	if ((int)sub.atoms.size() < min_core || ring_system_count(sub) == 0) {
		fell_back = true;
		return core;
	}
	return sub;
}

// Canonical, order-independent signature of a core: element histogram + bond count +
// aromatic-atom count + ring-system count. Two cores with different signatures cannot
// be isomorphic, so signatures bucket candidates cheaply before VF2 confirmation.
static std::string core_signature(const mol2_molecule& core) {
	std::map<std::string, int> hist;
	for (sz i = 0; i < core.atoms.size(); ++i)
		hist[core.atoms[i].element]++;

	std::vector<bool> arom_atom(core.atoms.size(), false);
	for (sz b = 0; b < core.bonds.size(); ++b)
		if (core.bonds[b].aromatic) {
			arom_atom[core.bonds[b].a] = true;
			arom_atom[core.bonds[b].b] = true;
		}
	int arom = 0;
	for (sz i = 0; i < arom_atom.size(); ++i) if (arom_atom[i]) ++arom;

	std::ostringstream s;
	for (std::map<std::string, int>::const_iterator it = hist.begin(); it != hist.end(); ++it)
		s << it->first << it->second;
	s << "_b" << core.bonds.size();
	s << "_a" << arom;
	s << "_r" << ring_system_count(core);
	return s.str();
}

// ---------------------------------------------------------------------------
// Union-find for grouping.
// ---------------------------------------------------------------------------
struct union_find {
	std::vector<int> parent;
	explicit union_find(int n) : parent(n) { for (int i = 0; i < n; ++i) parent[i] = i; }
	int find(int x) { while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; } return x; }
	void unite(int a, int b) { int ra = find(a), rb = find(b); if (ra != rb) parent[ra] = rb; }
};

// Do cores A and B describe the SAME scaffold (isomorphic under the match mode)?
// Same signature guarantees equal atom counts, so a full VF2 monomorphism A->B is an
// isomorphism.
static bool cores_isomorphic(const mol2_molecule& a, const mol2_molecule& b, match_mode mode) {
	if (a.atoms.size() != b.atoms.size() || a.bonds.size() != b.bonds.size())
		return false;
	query_graph qa = query_graph_from_mol2(a);
	std::vector<std::vector<int> > matches = find_subgraph_matches(qa, b, mode);
	return !matches.empty();
}

// Shared-core fraction for near-scaffold merging. The largest partial match of the
// smaller core into the larger is divided by the LARGER core's atom count, making
// this a genuine similarity (shared atoms / bigger scaffold) rather than a containment
// test: a small ring buried in a big scaffold scores low, not 1.0. Two scaffolds must
// therefore be close in BOTH size and structure to merge.
static double shared_core_fraction(const mol2_molecule& a, const mol2_molecule& b, match_mode mode) {
	const mol2_molecule& small = (a.atoms.size() <= b.atoms.size()) ? a : b;
	const mol2_molecule& big   = (a.atoms.size() <= b.atoms.size()) ? b : a;
	if (big.atoms.empty()) return 0.0;
	query_graph qs = query_graph_from_mol2(small);
	sz partial = max_partial_match(qs, big, mode);
	return (double)partial / (double)big.atoms.size();
}

// ---------------------------------------------------------------------------
// Minimal from-scratch mol2 writer for a freshly-built core (write_mol2 needs
// raw_lines, which a synthesized core has none of). Emits a valid Tripos mol2 the
// user can feed to --prepare_tether --scaffold_mol2.
// ---------------------------------------------------------------------------
static void write_fresh_mol2(const mol2_molecule& mol, const std::string& name,
                             const std::string& filename) {
	std::ofstream out(filename.c_str());
	if (!out)
		throw std::runtime_error("cannot open core mol2 for writing: " + filename);
	out << "@<TRIPOS>MOLECULE\n";
	out << name << "\n";
	out << mol.atoms.size() << " " << mol.bonds.size() << " 0 0 0\n";
	out << "SMALL\nNO_CHARGES\n";
	out << "@<TRIPOS>ATOM\n";
	out << std::fixed << std::setprecision(4);
	for (sz i = 0; i < mol.atoms.size(); ++i) {
		const mol2_atom& a = mol.atoms[i];
		out << std::setw(7) << (int)(i + 1) << ' '
		    << std::left << std::setw(8) << a.name << std::right << ' '
		    << std::setw(10) << a.coord[0] << ' '
		    << std::setw(10) << a.coord[1] << ' '
		    << std::setw(10) << a.coord[2] << ' '
		    << std::left << std::setw(5) << a.sybyl << std::right
		    << " 1 <0> 0.0000\n";
	}
	out << "@<TRIPOS>BOND\n";
	for (sz b = 0; b < mol.bonds.size(); ++b)
		out << std::setw(6) << (int)(b + 1) << ' '
		    << (mol.bonds[b].a + 1) << ' ' << (mol.bonds[b].b + 1) << ' '
		    << mol.bonds[b].type << "\n";
}

// Sanitizes a molecule name into a filename-safe id (alnum, '_', '-', '.'; else '_').
static std::string safe_id(const std::string& name, sz fallback_index) {
	std::string s;
	for (sz i = 0; i < name.size(); ++i) {
		char c = name[i];
		if ((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') ||
		    (c >= '0' && c <= '9') || c == '_' || c == '-' || c == '.')
			s += c;
		else if (c == ' ' || c == '\t')
			s += '_';
	}
	if (s.empty()) {
		std::ostringstream o; o << "ligand_" << fallback_index; s = o.str();
	}
	return s;
}

// ---------------------------------------------------------------------------
// Driver.
// ---------------------------------------------------------------------------
int run_cluster_ligands(const cluster_options& opt) {
	try {
		if (opt.database.empty() || opt.out_clusters.empty()) {
			std::cerr << "ERROR: --cluster_ligands requires --database and --out_clusters.\n";
			return 1;
		}
		match_mode mode = opt.strict_bonds ? MATCH_STRICT_BONDS : MATCH_ELEMENT_CONNECTIVITY;

		std::vector<int> skipped_blocks;
		std::vector<mol2_molecule> mols = read_multi_mol2(opt.database, &skipped_blocks);
		if (mols.empty()) {
			std::cerr << "ERROR: no readable molecules in " << opt.database << ".\n";
			return 1;
		}

		std::cout << "cluster_ligands:\n";
		std::cout << "  database : " << opt.database << " (" << mols.size() << " molecules read";
		if (!skipped_blocks.empty()) std::cout << ", " << skipped_blocks.size() << " unparsable blocks skipped";
		std::cout << ")\n";
		std::cout << "  matching : " << (opt.strict_bonds ? "element + strict bonds" : "element + connectivity")
		          << ";  min_core " << opt.min_core << "  max_core " << opt.max_core
		          << "  sim " << opt.sim << "\n";

		sz N = mols.size();
		std::vector<mol2_molecule> cores(N);
		std::vector<std::string>   sigs(N);
		std::vector<std::string>   ids(N);
		std::vector<bool>          clusterable(N, false);
		std::vector<std::string>   reason(N);       // why a ligand is a singleton (if so)
		std::map<std::string, int> seen_ids;        // disambiguate duplicate mol_name entries

		if (!opt.core_dir.empty())
			mkdir(opt.core_dir.c_str(), 0755);   // create if absent; harmless if it exists

		for (sz i = 0; i < N; ++i) {
			std::string base_id = safe_id(mols[i].mol_name, i);
			int count = ++seen_ids[base_id];
			if (count > 1) {
				std::ostringstream dis; dis << base_id << "_" << count;
				ids[i] = dis.str();
				std::cerr << "WARNING: duplicate molecule name '" << base_id
				          << "' at index " << i << "; renamed to '" << ids[i] << "'\n";
			} else {
				ids[i] = base_id;
			}
			mol2_molecule heavy = heavy_only(mols[i]);
			cores[i] = murcko_core(heavy);
			int csz = (int)cores[i].atoms.size();
			int rings = ring_system_count(cores[i]);
			if (rings == 0) {
				reason[i] = "acyclic (no ring system to anchor a scaffold)";
			} else if (csz < opt.min_core) {
				std::ostringstream r; r << "core too small (" << csz << " < min_core " << opt.min_core << ")";
				reason[i] = r.str();
			} else if (csz > opt.max_core) {
				std::ostringstream r; r << "core too large (" << csz << " > max_core " << opt.max_core << ")";
				reason[i] = r.str();
			} else {
				clusterable[i] = true;
				sigs[i] = core_signature(cores[i]);
			}
		}

		// --- Group clusterable ligands: signature buckets, VF2-confirmed. ---
		union_find uf((int)N);

		// Bucket by signature, then within a bucket unite pairs whose cores are isomorphic.
		std::map<std::string, std::vector<int> > buckets;
		for (sz i = 0; i < N; ++i)
			if (clusterable[i]) buckets[sigs[i]].push_back((int)i);

		for (std::map<std::string, std::vector<int> >::iterator it = buckets.begin(); it != buckets.end(); ++it) {
			std::vector<int>& members = it->second;
			for (sz a = 0; a < members.size(); ++a)
				for (sz b = a + 1; b < members.size(); ++b)
					if (uf.find(members[a]) != uf.find(members[b]) &&
					    cores_isomorphic(cores[members[a]], cores[members[b]], mode))
						uf.unite(members[a], members[b]);
		}

		// Optional near-scaffold merge across buckets when --sim < 1.0.
		if (opt.sim < 1.0) {
			std::vector<int> cl;
			for (sz i = 0; i < N; ++i) if (clusterable[i]) cl.push_back((int)i);
			for (sz a = 0; a < cl.size(); ++a)
				for (sz b = a + 1; b < cl.size(); ++b) {
					if (uf.find(cl[a]) == uf.find(cl[b])) continue;
					if (shared_core_fraction(cores[cl[a]], cores[cl[b]], mode) >= opt.sim)
						uf.unite(cl[a], cl[b]);
				}
		}

		// --- Collect clusters (roots with >= 1 clusterable member). ---
		std::map<int, std::vector<int> > groups; // root -> member indices
		for (sz i = 0; i < N; ++i)
			if (clusterable[i]) groups[uf.find((int)i)].push_back((int)i);

		// Order clusters by descending size, then by first member id, so ids are stable.
		std::vector<std::vector<int> > clusters;
		for (std::map<int, std::vector<int> >::iterator it = groups.begin(); it != groups.end(); ++it)
			clusters.push_back(it->second);
		// simple descending-size sort
		for (sz i = 0; i < clusters.size(); ++i)
			for (sz j = i + 1; j < clusters.size(); ++j)
				if (clusters[j].size() > clusters[i].size())
					std::swap(clusters[i], clusters[j]);

		// --- Write clusters.txt ---
		std::ofstream out(opt.out_clusters.c_str());
		if (!out) {
			std::cerr << "ERROR: cannot open --out_clusters for writing: " << opt.out_clusters << "\n";
			return 1;
		}
		out << "# clusters from " << opt.database << "\n";
		out << "# format: '# cluster <id> size <n> core_atoms <k> rings <r> rigid <0/1> sig <signature>'\n";
		out << "#         then 'member <ligand_id>' lines, then 'core_idx <repr> : <orig mol2 atom ids>'\n";

		int multi_clusters = 0, singletons_core = 0;
		std::map<int, int> size_hist;

		for (sz c = 0; c < clusters.size(); ++c) {
			const std::vector<int>& mem = clusters[c];
			int rep = mem[0];
			int csz = (int)cores[rep].atoms.size();
			int rings = ring_system_count(cores[rep]);
			bool rigid = core_is_rigid(cores[rep]);
			size_hist[(int)mem.size()]++;
			if (mem.size() >= 2) ++multi_clusters; else ++singletons_core;

			// Optional RIGID sub-core (aromatic/sp2 largest connected component).
			mol2_molecule rcore;
			bool rc_fell_back = false;
			int rc_atoms = 0;
			if (opt.rigid_core) {
				rcore = rigid_subcore(cores[rep], opt.min_core, rc_fell_back);
				rc_atoms = (int)rcore.atoms.size();
			}

			out << "# cluster " << (int)c << " size " << (int)mem.size()
			    << " core_atoms " << csz << " rings " << rings
			    << " rigid " << (rigid ? 1 : 0);
			if (opt.rigid_core)
				out << " rigidcore_atoms " << rc_atoms << (rc_fell_back ? " (fallback=full_core)" : "");
			out << " sig " << sigs[rep] << "\n";
			for (sz k = 0; k < mem.size(); ++k)
				out << "member " << ids[mem[k]] << "\n";
			out << "core_idx " << ids[rep] << " :";
			for (sz i = 0; i < cores[rep].atoms.size(); ++i)
				out << " " << cores[rep].atoms[i].id;   // original mol2 atom ids
			out << "\n";

			// Optional per-cluster core mol2 for STEP 3 (--prepare_tether --scaffold_mol2).
			if (!opt.core_dir.empty() && mem.size() >= 2) {
				std::ostringstream fn;
				fn << opt.core_dir << "/cluster_" << (int)c << "_core.mol2";
				try {
					std::ostringstream cn; cn << "cluster_" << (int)c << "_core";
					write_fresh_mol2(cores[rep], cn.str(), fn.str());
				} catch (const std::exception& e) {
					std::cerr << "WARNING: " << e.what() << "\n";
				}
				if (opt.rigid_core) {
					std::ostringstream rfn;
					rfn << opt.core_dir << "/cluster_" << (int)c << "_rigidcore.mol2";
					try {
						std::ostringstream rn; rn << "cluster_" << (int)c << "_rigidcore";
						write_fresh_mol2(rcore, rn.str(), rfn.str());
					} catch (const std::exception& e) {
						std::cerr << "WARNING: " << e.what() << "\n";
					}
				}
			}
		}

		// Un-clusterable singletons (acyclic / core out of bounds), with reasons.
		out << "#\n# unclustered ligands (reason)\n";
		int unclustered = 0;
		for (sz i = 0; i < N; ++i)
			if (!clusterable[i]) {
				out << "singleton " << ids[i] << " : " << reason[i] << "\n";
				++unclustered;
			}

		// --- Console summary ---
		std::cout << "  clusters : " << multi_clusters << " multi-member, "
		          << singletons_core << " lone-scaffold, "
		          << unclustered << " unclustered (acyclic/out-of-bounds)\n";
		std::cout << "  size distribution:";
		for (std::map<int, int>::iterator it = size_hist.begin(); it != size_hist.end(); ++it)
			std::cout << " " << it->second << "x[" << it->first << "]";
		std::cout << "\n";
		std::cout << "  wrote " << opt.out_clusters << "\n";
		if (!opt.core_dir.empty()) {
			std::cout << "  wrote per-cluster core mol2 -> " << opt.core_dir << "/cluster_<id>_core.mol2\n";
			if (opt.rigid_core)
				std::cout << "  wrote per-cluster RIGID sub-core mol2 -> " << opt.core_dir << "/cluster_<id>_rigidcore.mol2\n";
		}
		return 0;
	} catch (const std::exception& e) {
		std::cerr << "ERROR (cluster_ligands): " << e.what() << "\n";
		return 1;
	}
}
