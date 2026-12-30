// Standalone binary DRAT proof verifier (RUP + full RAT + clause deletion).
// Usage: verify_drat <cnf_file> <binary_drat_file>
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;

struct Clause {
  vector<int> lits;
  bool active = true;
};

struct DratVerifier {
  int num_vars = 0;
  vector<Clause> db;
  unordered_map<uint64_t, vector<int>> hash_idx;

  static uint64_t hash_clause(const vector<int> &lits) {
    vector<int> s = lits;
    sort(s.begin(), s.end());
    uint64_t h = 1469598103934665603ULL;
    for (int x : s) {
      h ^= static_cast<uint64_t>(static_cast<uint32_t>(x));
      h *= 1099511628211ULL;
    }
    return h;
  }

  static bool same_clause_set(const vector<int> &a, const vector<int> &b) {
    if (a.size() != b.size()) return false;
    vector<int> sa = a, sb = b;
    sort(sa.begin(), sa.end());
    sort(sb.begin(), sb.end());
    return sa == sb;
  }

  static bool is_tautology(const vector<int> &lits) {
    vector<int> s = lits;
    sort(s.begin(), s.end());
    for (int x : s) {
      if (binary_search(s.begin(), s.end(), -x)) return true;
    }
    return false;
  }

  void add_clause_raw(const vector<int> &lits) {
    int id = static_cast<int>(db.size());
    for (int l : lits) num_vars = max(num_vars, abs(l));
    db.push_back({lits, true});
    hash_idx[hash_clause(lits)].push_back(id);
  }

  bool delete_clause(const vector<int> &lits) {
    auto it = hash_idx.find(hash_clause(lits));
    if (it == hash_idx.end()) return false;
    for (int id : it->second) {
      if (db[id].active && same_clause_set(db[id].lits, lits)) {
        db[id].active = false;
        return true;
      }
    }
    return false;
  }

  bool is_rup(const vector<int> &C) const {
    vector<int8_t> val(num_vars + 1, 0);
    auto lit_val = [&](int l) -> int8_t {
      int v = abs(l);
      if (v > num_vars) return 0;
      return l > 0 ? val[v] : -val[v];
    };
    auto assign = [&](int l) -> bool {
      int v = abs(l);
      int8_t target = (l > 0) ? 1 : -1;
      if (val[v] == 0) {
        val[v] = target;
        return true;
      }
      return val[v] == target;
    };

    for (int l : C) {
      if (!assign(-l)) return true;
    }

    bool changed = true;
    while (changed) {
      changed = false;
      for (const auto &cl : db) {
        if (!cl.active) continue;
        int unass = 0;
        int unit_lit = 0;
        bool sat = false;
        for (int l : cl.lits) {
          int8_t lv = lit_val(l);
          if (lv == 1) {
            sat = true;
            break;
          }
          if (lv == 0) {
            unass++;
            unit_lit = l;
            if (unass > 1) break;
          }
        }
        if (sat) continue;
        if (unass == 0) return true;
        if (unass == 1) {
          if (!assign(unit_lit)) return true;
          changed = true;
        }
      }
    }
    return false;
  }

  bool is_rat(const vector<int> &C) const {
    if (C.empty()) return false;
    int neg_pivot = -C[0];
    for (const auto &cl : db) {
      if (!cl.active) continue;
      bool has_neg = false;
      for (int l : cl.lits) {
        if (l == neg_pivot) {
          has_neg = true;
          break;
        }
      }
      if (!has_neg) continue;
      vector<int> resolvent = C;
      for (int l : cl.lits) {
        if (l != neg_pivot) resolvent.push_back(l);
      }
      sort(resolvent.begin(), resolvent.end());
      resolvent.erase(unique(resolvent.begin(), resolvent.end()), resolvent.end());
      if (is_tautology(resolvent)) continue;
      if (!is_rup(resolvent)) return false;
    }
    return true;
  }

  bool load_cnf(const string &path) {
    ifstream fin(path, ios::binary);
    if (!fin) return false;
    string raw((istreambuf_iterator<char>(fin)), istreambuf_iterator<char>());
    if (raw.empty() || raw.back() != '\n') return false;
    if (raw.find('\r') != string::npos || raw.find('\0') != string::npos) return false;

    auto parse_canon_int = [](const string &tok, int &out) -> bool {
      if (tok.empty()) return false;
      size_t start = 0;
      bool neg = false;
      if (tok[0] == '-') {
        neg = true;
        start = 1;
        if (tok.size() == 1 || tok[1] == '0') return false;
      } else if (tok.size() > 1 && tok[0] == '0') {
        return false;
      }
      int64_t val = 0;
      for (size_t i = start; i < tok.size(); i++) {
        char c = tok[i];
        if (c < '0' || c > '9') return false;
        val = val * 10 + (c - '0');
        if (val > 2000000000LL) return false;
      }
      out = static_cast<int>(neg ? -val : val);
      return true;
    };

    auto split_tokens = [](const string &line, vector<string> &toks) -> bool {
      toks.clear();
      if (line.empty() || line.front() == ' ' || line.back() == ' ') return false;
      size_t i = 0;
      while (i < line.size()) {
        size_t j = line.find(' ', i);
        if (j == string::npos) j = line.size();
        if (j == i) return false;
        toks.push_back(line.substr(i, j - i));
        i = j + 1;
      }
      return true;
    };

    bool saw_header = false;
    int declared_vars = 0, declared_clauses = 0;
    vector<string> toks;
    size_t pos = 0;
    while (pos < raw.size()) {
      size_t nl = raw.find('\n', pos);
      if (nl == string::npos) return false;
      string line = raw.substr(pos, nl - pos);
      pos = nl + 1;
      if (line.empty()) return false;
      if (line[0] == 'c') continue;
      if (line[0] == 'p') {
        if (saw_header) return false;
        if (!split_tokens(line, toks) || toks.size() != 4) return false;
        if (toks[0] != "p" || toks[1] != "cnf") return false;
        if (!parse_canon_int(toks[2], declared_vars) || !parse_canon_int(toks[3], declared_clauses)) return false;
        if (declared_vars <= 0 || declared_clauses <= 0) return false;
        num_vars = max(num_vars, declared_vars);
        saw_header = true;
        continue;
      }
      if (!saw_header) return false;
      if (!split_tokens(line, toks) || toks.size() < 2) return false;
      vector<int> cur;
      for (size_t i = 0; i < toks.size(); i++) {
        int x = 0;
        if (!parse_canon_int(toks[i], x)) return false;
        if (i + 1 == toks.size()) {
          if (x != 0) return false;
        } else {
          if (x == 0 || abs(x) > declared_vars) return false;
          cur.push_back(x);
        }
      }
      add_clause_raw(cur);
    }
    return saw_header && static_cast<int>(db.size()) == declared_clauses;
  }

  bool verify_binary_drat(const string &path, int &n_add, int &n_del, int &n_rup, int &n_rat) {
    ifstream fin(path, ios::binary);
    if (!fin) {
      cerr << "ERROR: cannot open DRAT file " << path << "\n";
      return false;
    }
    vector<uint8_t> buf((istreambuf_iterator<char>(fin)), istreambuf_iterator<char>());
    size_t pos = 0;
    n_add = n_del = n_rup = n_rat = 0;
    bool derived_empty = false;

    auto read_uleb128 = [&](uint32_t &out) -> bool {
      out = 0;
      unsigned shift = 0;
      while (pos < buf.size()) {
        uint8_t b = buf[pos++];
        out |= static_cast<uint32_t>(b & 0x7Fu) << shift;
        if ((b & 0x80u) == 0) return true;
        shift += 7;
        if (shift >= 32) return false;
      }
      return false;
    };

    while (pos < buf.size()) {
      uint8_t tag = buf[pos++];
      if (tag != 'a' && tag != 'd') {
        cerr << "REJECT: invalid binary DRAT tag 0x" << hex << static_cast<int>(tag) << dec
             << " at offset " << (pos - 1) << "\n";
        return false;
      }
      vector<int> cl;
      while (true) {
        uint32_t code = 0;
        if (!read_uleb128(code)) {
          cerr << "REJECT: truncated ULEB128 at offset " << pos << "\n";
          return false;
        }
        if (code == 0) break;
        int var = static_cast<int>(code >> 1);
        int lit = (code & 1u) ? -var : var;
        cl.push_back(lit);
        num_vars = max(num_vars, var);
      }

      if (tag == 'd') {
        n_del++;
        delete_clause(cl);
      } else {
        n_add++;
        if (is_rup(cl)) {
          n_rup++;
        } else if (is_rat(cl)) {
          n_rat++;
        } else {
          cerr << "REJECT: lemma #" << n_add << " (size " << cl.size()
               << ") is neither RUP nor RAT\n";
          return false;
        }
        if (cl.empty()) {
          derived_empty = true;
          break;
        }
        add_clause_raw(cl);
      }
    }
    if (!derived_empty) {
      cerr << "REJECT: DRAT stream ended without deriving empty clause\n";
      return false;
    }
    return true;
  }
};

int main(int argc, char **argv) {
  if (argc != 3) {
    cerr << "Usage: " << argv[0] << " <cnf_file> <binary_drat_file>\n";
    return 2;
  }
  DratVerifier v;
  if (!v.load_cnf(argv[1])) {
    cerr << "REJECT: failed to load CNF " << argv[1] << "\n";
    return 1;
  }
  int n_add = 0, n_del = 0, n_rup = 0, n_rat = 0;
  if (v.verify_binary_drat(argv[2], n_add, n_del, n_rup, n_rat)) {
    cout << "PASS DRAT " << argv[2] << " vars=" << v.num_vars
         << " clauses=" << v.db.size() - n_add + 1 << " adds=" << n_add
         << " rup=" << n_rup << " rat=" << n_rat << " dels=" << n_del << "\n";
    return 0;
  }
  return 1;
}
