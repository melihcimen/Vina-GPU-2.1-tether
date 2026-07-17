#include "smarts.h"

#include <map>
#include <cctype>
#include <stdexcept>
#include <sstream>

namespace {

// Element symbol for an atomic number, restricted to elements plausibly used in a
// small-molecule scaffold. Unknown numbers are rejected by the caller.
std::string element_from_z(int z) {
	static const char* tbl[] = {
		"",   "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne",
		"Na", "Mg", "Al", "Si", "P",  "S",  "Cl", "Ar", "K",  "Ca",
		"Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
		"Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr",
		"Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
		"Sb", "Te", "I"
	};
	const int n = (int)(sizeof(tbl) / sizeof(tbl[0]));
	if (z <= 0 || z >= n)
		return "";
	return tbl[z];
}

// The aliphatic organic subset writable without brackets.
bool is_aliphatic_organic(const std::string& s) {
	return s == "C" || s == "N" || s == "O" || s == "S" || s == "P" ||
	       s == "F" || s == "Cl" || s == "Br" || s == "I";
}

struct parser {
	const std::string& s;
	size_t i;
	query_graph q;
	int prev;                                     // previous chain atom (-1 = none)
	bond_pred pending;                            // explicit bond before next atom/ring (NONE = default)
	std::vector<int> branch_stack;                // saved `prev` at each open '('
	std::map<int, std::pair<int, bond_pred> > open_rings; // ring label -> (atom, bond pred)

	parser(const std::string& smarts) : s(smarts), i(0), prev(-1), pending(BOND_PRED_NONE) {}

	// this is what a good error looks like: it points at the column and the token.
	void fail(const std::string& why) const {
		std::ostringstream m;
		m << "SMARTS parse error at position " << i << " in \"" << s << "\": " << why;
		throw std::runtime_error(m.str());
	}

	int add_atom(const query_atom& a) {
		int idx = (int)q.atoms.size();
		q.atoms.push_back(a);
		if (prev >= 0) {
			query_bond b;
			b.a = prev;
			b.b = idx;
			b.pred = (pending == BOND_PRED_NONE) ? BPRED_SINGLE_OR_AROMATIC : pending;
			q.bonds.push_back(b);
		}
		pending = BOND_PRED_NONE;
		prev = idx;
		return idx;
	}

	bond_pred bond_from_symbol(char c) const {
		switch (c) {
			case '-': return BPRED_SINGLE;
			case '=': return BPRED_DOUBLE;
			case '#': return BPRED_TRIPLE;
			case ':': return BPRED_AROMATIC;
			case '~': return BPRED_ANY;
		}
		return BOND_PRED_NONE;
	}

	void close_or_open_ring(int label) {
		if (prev < 0)
			fail("ring-closure digit before any atom");
		std::map<int, std::pair<int, bond_pred> >::iterator it = open_rings.find(label);
		if (it == open_rings.end()) {
			open_rings[label] = std::make_pair(prev, pending);
			pending = BOND_PRED_NONE;
		} else {
			int other = it->second.first;
			bond_pred other_pred = it->second.second;
			open_rings.erase(it);
			// Prefer whichever occurrence gave an explicit bond symbol.
			bond_pred bp = (pending != BOND_PRED_NONE) ? pending
			             : (other_pred != BOND_PRED_NONE) ? other_pred
			             : BPRED_SINGLE_OR_AROMATIC;
			query_bond b;
			b.a = other;
			b.b = prev;
			b.pred = bp;
			q.bonds.push_back(b);
			pending = BOND_PRED_NONE;
		}
	}

	// Parses one bracket atom, with `i` pointing just past '['. Leaves `i` past ']'.
	query_atom parse_bracket() {
		query_atom a;
		a.element = "";
		bool have_symbol = false;
		bool saw_H = false;
		int hcount = 1;

		while (i < s.size() && s[i] != ']') {
			char c = s[i];
			if (c == '#') {
				++i;
				if (i >= s.size() || !std::isdigit((unsigned char)s[i]))
					fail("'#' must be followed by an atomic number");
				int z = 0;
				while (i < s.size() && std::isdigit((unsigned char)s[i]))
					z = z * 10 + (s[i++] - '0');
				std::string el = element_from_z(z);
				if (el.empty())
					fail("unknown atomic number after '#'");
				a.element = el;
				a.arom = AROM_ANY;
				have_symbol = true;
			} else if (c == '*') {
				a.element = "*";
				have_symbol = true;
				++i;
			} else if (c == '$') {
				fail("recursive SMARTS '$(...)' is not supported");
			} else if (c == ',' || c == ';' || c == '&' || c == '!') {
				fail("logical operators (, ; & !) are not supported");
			} else if (c == ':') {
				fail("atom maps ([X:n]) are not supported");
			} else if (c == 'H') {
				++i;
				if (i < s.size() && std::isdigit((unsigned char)s[i]))
					hcount = s[i++] - '0';
				else
					hcount = 1;
				saw_H = true;
			} else if (c == '+' || c == '-') {
				int sign = (c == '+') ? 1 : -1;
				++i;
				int mag = 1;
				if (i < s.size() && std::isdigit((unsigned char)s[i])) {
					mag = 0;
					while (i < s.size() && std::isdigit((unsigned char)s[i]))
						mag = mag * 10 + (s[i++] - '0');
				} else {
					// allow repeated signs, e.g. ++ == +2
					while (i < s.size() && s[i] == c) { ++mag; ++i; }
				}
				a.charge_set = true;
				a.charge = sign * mag;
			} else if (c == 'R' || c == 'r') {
				// ring membership (optionally after an element, e.g. [nR]); digits
				// (ring counts/sizes) are out of scope -> reject them explicitly.
				a.ring = RING_REQUIRED;
				++i;
				if (i < s.size() && std::isdigit((unsigned char)s[i]))
					fail("ring count/size digits after R/r are not supported (use bare [R] or [r])");
				if (!have_symbol) { a.element = "*"; }
			} else if (std::isupper((unsigned char)c)) {
				// aliphatic element symbol; try a two-letter symbol first (Cl, Br, ...)
				std::string sym(1, c);
				if (i + 1 < s.size() && std::islower((unsigned char)s[i + 1]))
					sym += s[i + 1];
				// Accept only real element symbols.
				bool two_ok = false, one_ok = false;
				if (sym.size() == 2) {
					// validate two-letter symbol against the Z table
					for (int z = 1; z <= 53; ++z) if (element_from_z(z) == sym) { two_ok = true; break; }
				}
				std::string one(1, c);
				for (int z = 1; z <= 53; ++z) if (element_from_z(z) == one) { one_ok = true; break; }
				if (two_ok) { a.element = sym; i += 2; }
				else if (one_ok) { a.element = one; i += 1; }
				else fail("unrecognized element symbol in bracket");
				a.arom = AROM_ALIPHATIC;
				have_symbol = true;
			} else if (c == 'c' || c == 'n' || c == 'o' || c == 's' || c == 'p') {
				a.element = std::string(1, (char)std::toupper((unsigned char)c));
				a.arom = AROM_AROMATIC;
				have_symbol = true;
				++i;
			} else {
				fail("unsupported character in bracket atom");
			}
		}
		if (i >= s.size())
			fail("unterminated bracket atom (missing ']')");
		++i; // consume ']'

		if (!have_symbol && a.ring == RING_ANY && !a.charge_set)
			fail("empty bracket atom");
		if (saw_H) {
			a.hcount = hcount;
			// Only [nH] (aromatic N, one H) is in scope.
			if (!(a.element == "N" && a.arom == AROM_AROMATIC && hcount == 1))
				fail("H-count specifications other than [nH] are not supported");
		}
		return a;
	}

	query_graph parse() {
		if (s.empty())
			fail("empty SMARTS string");
		while (i < s.size()) {
			char c = s[i];
			if (c == '(') {
				if (prev < 0)
					fail("branch '(' before any atom");
				branch_stack.push_back(prev);
				++i;
			} else if (c == ')') {
				if (branch_stack.empty())
					fail("unbalanced ')'");
				prev = branch_stack.back();
				branch_stack.pop_back();
				++i;
			} else if (c == '-' || c == '=' || c == '#' || c == ':' || c == '~') {
				if (pending != BOND_PRED_NONE)
					fail("two consecutive bond symbols");
				pending = bond_from_symbol(c);
				++i;
			} else if (c == '/' || c == '\\') {
				fail("directional bonds ('/', '\\\\') are not supported");
			} else if (c == '.') {
				fail("disconnected SMARTS ('.') is not supported");
			} else if (c == '>') {
				fail("reaction SMARTS ('>>') is not supported");
			} else if (std::isdigit((unsigned char)c)) {
				close_or_open_ring(c - '0');
				++i;
			} else if (c == '%') {
				++i;
				if (i + 1 >= s.size() || !std::isdigit((unsigned char)s[i]) || !std::isdigit((unsigned char)s[i + 1]))
					fail("'%' must be followed by exactly two digits");
				int label = (s[i] - '0') * 10 + (s[i + 1] - '0');
				i += 2;
				close_or_open_ring(100 + label); // offset so %nn labels never collide with single digits
			} else if (c == '[') {
				++i;
				query_atom a = parse_bracket();
				add_atom(a);
			} else if (c == '*') {
				query_atom a;
				a.element = "*";
				add_atom(a);
				++i;
			} else if (std::isupper((unsigned char)c)) {
				std::string sym(1, c);
				if ((c == 'C' && i + 1 < s.size() && s[i + 1] == 'l')) sym = "Cl";
				else if ((c == 'B' && i + 1 < s.size() && s[i + 1] == 'r')) sym = "Br";
				if (!is_aliphatic_organic(sym))
					fail("element '" + sym + "' must be written in brackets, e.g. [#n]");
				query_atom a;
				a.element = sym;
				a.arom = AROM_ALIPHATIC;
				add_atom(a);
				i += sym.size();
			} else if (c == 'c' || c == 'n' || c == 'o' || c == 's') {
				query_atom a;
				a.element = std::string(1, (char)std::toupper((unsigned char)c));
				a.arom = AROM_AROMATIC;
				add_atom(a);
				++i;
			} else {
				fail("unsupported character");
			}
		}
		if (!branch_stack.empty())
			fail("unbalanced '(' (missing ')')");
		if (!open_rings.empty())
			fail("unclosed ring-closure digit");
		if (q.atoms.empty())
			fail("no atoms parsed");
		q.build_adjacency();
		return q;
	}
};

} // namespace

query_graph parse_smarts(const std::string& smarts) {
	parser p(smarts);
	return p.parse();
}
