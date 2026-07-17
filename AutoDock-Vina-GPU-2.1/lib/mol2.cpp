#include "mol2.h"

#include <fstream>
#include <sstream>
#include <iomanip>
#include <stdexcept>
#include <boost/algorithm/string.hpp>

std::string element_from_sybyl(const std::string& sybyl) {
	std::string::size_type dot = sybyl.find('.');
	if (dot == std::string::npos)
		return sybyl;
	return sybyl.substr(0, dot);
}

int mol2_molecule::bond_between(int i, int j) const {
	if (i < 0 || (sz)i >= adj.size())
		return -1;
	for (sz k = 0; k < adj[i].size(); ++k)
		if (adj[i][k].first == j)
			return adj[i][k].second;
	return -1;
}

void mol2_molecule::build_adjacency() {
	adj.assign(atoms.size(), std::vector<std::pair<int, int> >());
	for (sz bi = 0; bi < bonds.size(); ++bi) {
		const mol2_bond& b = bonds[bi];
		adj[b.a].push_back(std::make_pair(b.b, (int)bi));
		adj[b.b].push_back(std::make_pair(b.a, (int)bi));
	}
}

// Maps a bond-type token to an integer bond order (aromatic/other -> 0).
static int order_from_bond_type(const std::string& type) {
	if (type == "1") return 1;
	if (type == "2") return 2;
	if (type == "3") return 3;
	if (type == "am") return 1; // amide bond behaves like a single bond for order purposes
	return 0;                   // "ar", "du", "un", "nc", ... : no plain integer order
}

mol2_molecule read_mol2(const std::string& filename) {
	std::ifstream in(filename.c_str());
	if (!in)
		throw std::runtime_error("Cannot open mol2 file: " + filename);

	mol2_molecule mol;
	std::string line;
	while (std::getline(in, line)) {
		// Normalize away a trailing '\r' so files authored on Windows round-trip cleanly.
		if (!line.empty() && line[line.size() - 1] == '\r')
			line.erase(line.size() - 1);
		mol.raw_lines.push_back(line);
	}

	// mol2 is section-based; a section begins at a line starting with "@<TRIPOS>".
	// We only need to interpret the ATOM and BOND sections; everything else is kept
	// verbatim in raw_lines for the writer.
	enum { SEC_NONE, SEC_ATOM, SEC_BOND, SEC_OTHER } section = SEC_NONE;
	// Maps a file atom id -> 0-based index into mol.atoms, so bonds can reference atoms.
	std::vector<int> id_to_index;
	int max_id = 0;

	for (sz li = 0; li < mol.raw_lines.size(); ++li) {
		const std::string& raw = mol.raw_lines[li];
		std::string trimmed = boost::algorithm::trim_copy(raw);

		if (boost::algorithm::starts_with(trimmed, "@<TRIPOS>")) {
			std::string tag = trimmed.substr(std::string("@<TRIPOS>").size());
			if (tag == "ATOM")      section = SEC_ATOM;
			else if (tag == "BOND") section = SEC_BOND;
			else                    section = SEC_OTHER;
			continue;
		}

		if (trimmed.empty() || trimmed[0] == '#')
			continue; // blank / comment line inside any section

		if (section == SEC_ATOM) {
			// atom_id atom_name x y z sybyl_type [subst_id subst_name charge ...]
			std::istringstream ss(trimmed);
			mol2_atom a;
			double x, y, z;
			if (!(ss >> a.id >> a.name >> x >> y >> z >> a.sybyl))
				throw std::runtime_error("Malformed mol2 ATOM record: " + raw);
			a.coord = vec(x, y, z);
			a.element = element_from_sybyl(a.sybyl);
			std::getline(ss, a.rest);               // remainder of the line (subst_id, charge, ...)
			a.rest = boost::algorithm::trim_copy(a.rest);
			a.raw_line = li;

			if (a.id > max_id) max_id = a.id;
			mol.atoms.push_back(a);
		} else if (section == SEC_BOND) {
			// bond_id origin_atom_id target_atom_id bond_type
			std::istringstream ss(trimmed);
			int bond_id, a1, a2;
			std::string type;
			if (!(ss >> bond_id >> a1 >> a2 >> type))
				throw std::runtime_error("Malformed mol2 BOND record: " + raw);

			// Resolve file atom ids -> 0-based indices (built lazily once all atoms are read).
			if (id_to_index.empty() && !mol.atoms.empty()) {
				id_to_index.assign(max_id + 1, -1);
				for (sz i = 0; i < mol.atoms.size(); ++i)
					id_to_index[mol.atoms[i].id] = (int)i;
			}
			if (a1 < 1 || a1 > max_id || a2 < 1 || a2 > max_id ||
			    id_to_index[a1] < 0 || id_to_index[a2] < 0)
				throw std::runtime_error("mol2 BOND references an unknown atom id: " + raw);

			mol2_bond b;
			b.a = id_to_index[a1];
			b.b = id_to_index[a2];
			b.type = type;
			b.order = order_from_bond_type(type);
			b.aromatic = (type == "ar");
			mol.bonds.push_back(b);
		}
		// SEC_OTHER / SEC_NONE: nothing to parse; line is preserved in raw_lines.
	}

	if (mol.atoms.empty())
		throw std::runtime_error("mol2 file has no ATOM records: " + filename);

	mol.build_adjacency();
	return mol;
}

// Formats one ATOM record with (possibly updated) coordinates, preserving id, name,
// Sybyl type, and all trailing columns. Column widths mirror common mol2 writers.
static std::string format_atom_line(const mol2_atom& a) {
	std::ostringstream out;
	out << std::setw(7) << a.id << ' '
	    << std::left << std::setw(8) << a.name << std::right << ' '
	    << std::fixed << std::setprecision(4)
	    << std::setw(10) << a.coord[0] << ' '
	    << std::setw(10) << a.coord[1] << ' '
	    << std::setw(10) << a.coord[2] << ' '
	    << std::left << std::setw(5) << a.sybyl << std::right;
	if (!a.rest.empty())
		out << ' ' << a.rest;
	return out.str();
}

void write_mol2(const mol2_molecule& mol, const std::string& filename) {
	std::ofstream out(filename.c_str());
	if (!out)
		throw std::runtime_error("Cannot open mol2 file for writing: " + filename);

	// Map raw-line index -> atom index, so we can substitute coordinates in place.
	std::vector<int> line_to_atom(mol.raw_lines.size(), -1);
	for (sz i = 0; i < mol.atoms.size(); ++i)
		if (mol.atoms[i].raw_line < line_to_atom.size())
			line_to_atom[mol.atoms[i].raw_line] = (int)i;

	for (sz li = 0; li < mol.raw_lines.size(); ++li) {
		if (line_to_atom[li] >= 0)
			out << format_atom_line(mol.atoms[line_to_atom[li]]) << '\n';
		else
			out << mol.raw_lines[li] << '\n';
	}
}
