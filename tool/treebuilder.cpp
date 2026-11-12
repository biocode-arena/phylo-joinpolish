#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using std::size_t;

namespace {

constexpr double kMinBranch = 1.0e-6;
constexpr double kFallbackDistance = 4.0;

struct Options {
  std::string msa_path;
  std::string out_path;
  int threads = 1;
};

struct Alignment {
  std::vector<std::string> names;
  std::vector<uint8_t> states;
  int n = 0;
  int sites = 0;
  int symbols = 4;
  bool protein = false;
};

struct Node {
  int left = -1;
  int right = -1;
  double left_len = kMinBranch;
  double right_len = kMinBranch;
};

struct Edge {
  int to = -1;
  double len = kMinBranch;
  int msg = -1;
};

using Adjacency = std::vector<std::vector<Edge>>;

struct LikelihoodModel {
  std::vector<double> pi;
  bool dna_gtr = false;
  double eval[4] = {0.0, 0.0, 0.0, 0.0};
  double evec[4][4] = {};
};

struct NniMove {
  double delta = 0.0;
  int u = -1;
  int v = -1;
  int x = -1;
  int y = -1;
};

[[noreturn]] void die(const std::string& msg) {
  std::cerr << "treebuilder: " << msg << "\n";
  std::exit(1);
}

int parse_int(const char* s) {
  char* end = nullptr;
  long v = std::strtol(s, &end, 10);
  if (!s[0] || (end && *end) || v < 1 || v > 4096) die("invalid thread count");
  return static_cast<int>(v);
}

Options parse_args(int argc, char** argv) {
  if (argc != 4) die("usage: treebuilder <msa.fasta> <out.nwk> <threads>");
  return Options{argv[1], argv[2], parse_int(argv[3])};
}

std::string trim_cr(std::string s) {
  if (!s.empty() && s.back() == '\r') s.pop_back();
  return s;
}

bool is_gap_char(unsigned char c) {
  return c == '-' || c == '?' || c == '.' || c == '~';
}

bool is_protein_only_letter(unsigned char c) {
  switch (std::toupper(c)) {
    case 'E': case 'F': case 'I': case 'L': case 'P':
    case 'Q': case 'Z': case 'J': case 'O':
      return true;
    default:
      return false;
  }
}

uint8_t dna_state(unsigned char c) {
  switch (std::toupper(c)) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': case 'U': return 3;
    default: return 255;
  }
}

uint8_t aa_state(unsigned char c) {
  switch (std::toupper(c)) {
    case 'A': return 0;
    case 'R': return 1;
    case 'N': return 2;
    case 'D': return 3;
    case 'C': return 4;
    case 'Q': return 5;
    case 'E': return 6;
    case 'G': return 7;
    case 'H': return 8;
    case 'I': return 9;
    case 'L': return 10;
    case 'K': return 11;
    case 'M': return 12;
    case 'F': return 13;
    case 'P': return 14;
    case 'S': return 15;
    case 'T': return 16;
    case 'W': return 17;
    case 'Y': return 18;
    case 'V': return 19;
    default: return 255;
  }
}

Alignment read_fasta(const std::string& path) {
  std::ifstream in(path);
  if (!in) die("cannot open input FASTA: " + path);

  std::vector<std::string> names;
  std::vector<std::string> seqs;
  std::string line, current;
  bool saw_header = false;

  while (std::getline(in, line)) {
    line = trim_cr(line);
    if (line.empty()) continue;
    if (line[0] == '>') {
      if (saw_header) seqs.push_back(current);
      current.clear();
      saw_header = true;
      std::string name = line.substr(1);
      size_t a = 0;
      while (a < name.size() && std::isspace(static_cast<unsigned char>(name[a]))) ++a;
      size_t b = a;
      while (b < name.size() && !std::isspace(static_cast<unsigned char>(name[b]))) ++b;
      if (a == b) die("empty FASTA sequence name");
      names.push_back(name.substr(a, b - a));
    } else {
      if (!saw_header) die("FASTA sequence data before first header");
      for (unsigned char c : line) {
        if (!std::isspace(c)) current.push_back(static_cast<char>(c));
      }
    }
  }
  if (saw_header) seqs.push_back(current);
  if (names.empty()) die("empty FASTA");
  if (names.size() != seqs.size()) die("malformed FASTA");

  const int n = static_cast<int>(names.size());
  const int sites = static_cast<int>(seqs[0].size());
  if (sites <= 0) die("empty alignment");
  for (int i = 1; i < n; ++i) {
    if (static_cast<int>(seqs[i].size()) != sites) {
      die("input is not a rectangular multiple sequence alignment");
    }
  }

  bool protein = false;
  for (const auto& s : seqs) {
    for (unsigned char c : s) {
      if (!is_gap_char(c) && is_protein_only_letter(c)) protein = true;
    }
  }

  Alignment aln;
  aln.names = std::move(names);
  aln.n = n;
  aln.sites = sites;
  aln.symbols = protein ? 20 : 4;
  aln.protein = protein;
  aln.states.resize(static_cast<size_t>(n) * sites);

  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < sites; ++k) {
      uint8_t v = protein ? aa_state(seqs[i][k]) : dna_state(seqs[i][k]);
      aln.states[static_cast<size_t>(i) * sites + k] = v;
    }
  }
  return aln;
}

std::string quote_newick_label(const std::string& s) {
  bool quote = s.empty();
  for (unsigned char c : s) {
    if (!(std::isalnum(c) || c == '_' || c == '-' || c == '.')) {
      quote = true;
      break;
    }
  }
  if (!quote) return s;
  std::string out = "'";
  for (char c : s) {
    if (c == '\'') out += "''";
    else out += c;
  }
  out += "'";
  return out;
}

struct LowerTriMatrix {
  int m = 0;
  std::vector<float> data;

  explicit LowerTriMatrix(int max_nodes) : m(max_nodes) {
    const size_t cells = static_cast<size_t>(m) * (m - 1) / 2;
    data.assign(cells, 0.0f);
  }

  inline size_t index(int a, int b) const {
    if (a < b) std::swap(a, b);
    return static_cast<size_t>(a) * (a - 1) / 2 + b;
  }

  inline float get(int a, int b) const {
    if (a == b) return 0.0f;
    return data[index(a, b)];
  }

  inline void set(int a, int b, float v) {
    if (a != b) data[index(a, b)] = v;
  }
};

double corrected_distance(double p, bool protein) {
  if (protein) {
    constexpr double pmax = 19.0 / 20.0;
    const double alpha = 0.70;
    p = std::min(p, 0.94);
    double inner = std::max(1.0e-4, 1.0 - p / pmax);
    return alpha * (std::pow(inner, -1.0 / alpha) - 1.0);
  }

  constexpr double pmax = 0.75;
  const double alpha = 2.0;
  p = std::min(p, 0.745);
  double inner = std::max(1.0e-4, 1.0 - p / pmax);
  return 0.75 * alpha * (std::pow(inner, -1.0 / alpha) - 1.0);
}

void compute_distances(const Alignment& aln, LowerTriMatrix& dist, int threads) {
  const int n = aln.n;
  const int sites = aln.sites;
  const int symbols = aln.symbols;
  const uint8_t* states = aln.states.data();
  const double gap_weight = aln.protein ? 0.10 : 0.16;

#pragma omp parallel for num_threads(threads) schedule(dynamic, 4)
  for (int i = 1; i < n; ++i) {
    const uint8_t* si = states + static_cast<size_t>(i) * sites;
    for (int j = 0; j < i; ++j) {
      const uint8_t* sj = states + static_cast<size_t>(j) * sites;
      int both = 0;
      int diff = 0;
      int gap_one = 0;
      for (int k = 0; k < sites; ++k) {
        const uint8_t a = si[k], b = sj[k];
        if (a < symbols && b < symbols) {
          ++both;
          diff += (a != b);
        } else if ((a < symbols) != (b < symbols)) {
          ++gap_one;
        }
      }
      const double denom = both + gap_weight * gap_one;
      double d = kFallbackDistance;
      if (denom > 0.0) {
        const double p = (diff + gap_weight * gap_one) / denom;
        d = corrected_distance(p, aln.protein);
        if (!std::isfinite(d)) d = kFallbackDistance;
      }
      dist.set(i, j, static_cast<float>(std::min(12.0, std::max(1.0e-5, d))));
    }
  }
}

std::vector<double> initial_row_sums(const LowerTriMatrix& dist, int n, int threads) {
  std::vector<double> rows(n, 0.0);
#pragma omp parallel num_threads(threads)
  {
    std::vector<double> local(n, 0.0);
#pragma omp for schedule(static)
    for (int i = 1; i < n; ++i) {
      double ri = 0.0;
      for (int j = 0; j < i; ++j) {
        const double d = dist.get(i, j);
        ri += d;
        local[j] += d;
      }
      local[i] += ri;
    }
#pragma omp critical
    {
      for (int i = 0; i < n; ++i) rows[i] += local[i];
    }
  }
  return rows;
}

struct PairChoice {
  int a = -1;
  int b = -1;
};

PairChoice choose_neighbor_pair(const LowerTriMatrix& dist,
                                const std::vector<int>& active,
                                const std::vector<double>& row_sum,
                                std::vector<double>& q_bound) {
  const int m = static_cast<int>(active.size());
  const int rescan_limit = (m > 2000) ? 96 : m;
  int rescans = 0;
  double best_q = std::numeric_limits<double>::infinity();
  int best_a = -1, best_b = -1;

  auto scan_row = [&](int ii) {
    const int a = active[ii];
    double row_best = std::numeric_limits<double>::infinity();
    int row_best_b = -1;
    for (int jj = 0; jj < m; ++jj) {
      if (ii == jj) continue;
      const int b = active[jj];
      const double q = (m - 2.0) * dist.get(a, b) - row_sum[a] - row_sum[b];
      if (q < row_best) {
        row_best = q;
        row_best_b = b;
      }
    }
    q_bound[a] = row_best;
    if (row_best < best_q) {
      best_q = row_best;
      best_a = a;
      best_b = row_best_b;
    }
  };

  for (int ii = 0; ii < m; ++ii) {
    if (!std::isfinite(q_bound[active[ii]])) scan_row(ii);
  }

  for (int ii = 0; ii < m; ++ii) {
    const int a = active[ii];
    if (q_bound[a] >= best_q) continue;
    if (rescans++ >= rescan_limit) break;
    scan_row(ii);
  }

  if (best_a < 0 || best_b < 0) die("neighbor joining failed to find a pair");
  return PairChoice{best_a, best_b};
}

double clean_length(double x) {
  if (!std::isfinite(x)) return kMinBranch;
  return std::max(kMinBranch, std::min(10.0, x));
}

std::vector<Node> dynamic_neighbor_joining(const Alignment& aln, int threads,
                                           int& root_a, int& root_b, int& root_c,
                                           double& len_a, double& len_b, double& len_c) {
  const int n = aln.n;
  std::vector<Node> nodes(std::max(2 * n - 1, 1));
  if (n <= 2) return nodes;

  LowerTriMatrix dist(2 * n - 1);
  compute_distances(aln, dist, threads);
  std::vector<double> row_sum(2 * n - 1, 0.0);
  {
    std::vector<double> init = initial_row_sums(dist, n, threads);
    std::copy(init.begin(), init.end(), row_sum.begin());
  }

  std::vector<int> active;
  std::vector<int> pos(2 * n - 1, -1);
  active.reserve(n);
  for (int i = 0; i < n; ++i) {
    pos[i] = i;
    active.push_back(i);
  }

  std::vector<double> q_bound(2 * n - 1, -std::numeric_limits<double>::infinity());
  int next_node = n;

  auto remove_active = [&](int id) {
    int p = pos[id];
    int last = active.back();
    active[p] = last;
    pos[last] = p;
    active.pop_back();
    pos[id] = -1;
  };

  while (active.size() > 3) {
    const int m = static_cast<int>(active.size());
    const PairChoice pair = choose_neighbor_pair(dist, active, row_sum, q_bound);
    int a = pair.a, b = pair.b;
    if (a > b) std::swap(a, b);
    const double dab = std::max<double>(dist.get(a, b), 1.0e-5);
    double limb_a = 0.5 * dab;
    if (m > 2) limb_a += (row_sum[a] - row_sum[b]) / (2.0 * (m - 2));
    const double limb_b = dab - limb_a;

    const int u = next_node++;
    nodes[u].left = a;
    nodes[u].right = b;
    nodes[u].left_len = clean_length(limb_a);
    nodes[u].right_len = clean_length(limb_b);

    std::vector<std::pair<int, float>> new_dist;
    new_dist.reserve(active.size());
    double sum_u = 0.0;
    for (int k : active) {
      if (k == a || k == b) continue;
      const double duk = 0.5 * (dist.get(a, k) + dist.get(b, k) - dab);
      const float d = static_cast<float>(clean_length(duk));
      new_dist.emplace_back(k, d);
      sum_u += d;
    }
    for (const auto& kv : new_dist) {
      const int k = kv.first;
      const double d = kv.second;
      row_sum[k] += d - dist.get(a, k) - dist.get(b, k);
      dist.set(u, k, static_cast<float>(d));
    }
    row_sum[u] = sum_u;

    remove_active(a);
    remove_active(b);
    pos[u] = static_cast<int>(active.size());
    active.push_back(u);
    q_bound[u] = -std::numeric_limits<double>::infinity();
  }

  root_a = active[0];
  root_b = active[1];
  root_c = active[2];
  const double dab = dist.get(root_a, root_b);
  const double dac = dist.get(root_a, root_c);
  const double dbc = dist.get(root_b, root_c);
  len_a = clean_length(0.5 * (dab + dac - dbc));
  len_b = clean_length(0.5 * (dab + dbc - dac));
  len_c = clean_length(0.5 * (dac + dbc - dab));
  return nodes;
}

std::string format_len(double x) {
  std::ostringstream ss;
  ss << std::fixed << std::setprecision(8) << clean_length(x);
  return ss.str();
}

void add_edge(Adjacency& adj, int a, int b, double len) {
  len = clean_length(len);
  adj[a].push_back(Edge{b, len, -1});
  adj[b].push_back(Edge{a, len, -1});
}

Adjacency build_adjacency(int n, const std::vector<Node>& nodes,
                          int root_a, int root_b, int root_c,
                          double len_a, double len_b, double len_c) {
  const int root = 2 * n - 3;
  Adjacency adj(2 * n - 2);
  for (int u = n; u < root; ++u) {
    if (nodes[u].left >= 0) {
      add_edge(adj, u, nodes[u].left, nodes[u].left_len);
      add_edge(adj, u, nodes[u].right, nodes[u].right_len);
    }
  }
  add_edge(adj, root, root_a, len_a);
  add_edge(adj, root, root_b, len_b);
  add_edge(adj, root, root_c, len_c);
  return adj;
}

std::vector<double> estimate_frequencies(const Alignment& aln) {
  std::vector<double> pi(aln.symbols, 0.5);
  for (uint8_t v : aln.states) {
    if (v < aln.symbols) pi[v] += 1.0;
  }
  const double sum = std::accumulate(pi.begin(), pi.end(), 0.0);
  for (double& x : pi) x /= sum;
  return pi;
}

void jacobi_eigen4(double a[4][4], double v[4][4], double d[4]) {
  for (int i = 0; i < 4; ++i) {
    for (int j = 0; j < 4; ++j) v[i][j] = (i == j) ? 1.0 : 0.0;
  }

  for (int iter = 0; iter < 80; ++iter) {
    int p = 0, q = 1;
    double best = std::abs(a[p][q]);
    for (int i = 0; i < 4; ++i) {
      for (int j = i + 1; j < 4; ++j) {
        if (std::abs(a[i][j]) > best) {
          best = std::abs(a[i][j]);
          p = i;
          q = j;
        }
      }
    }
    if (best < 1.0e-13) break;

    const double app = a[p][p];
    const double aqq = a[q][q];
    const double apq = a[p][q];
    const double phi = 0.5 * std::atan2(2.0 * apq, aqq - app);
    const double c = std::cos(phi);
    const double s = std::sin(phi);

    for (int k = 0; k < 4; ++k) {
      if (k == p || k == q) continue;
      const double akp = a[k][p];
      const double akq = a[k][q];
      a[k][p] = a[p][k] = c * akp - s * akq;
      a[k][q] = a[q][k] = s * akp + c * akq;
    }
    a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
    a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
    a[p][q] = a[q][p] = 0.0;

    for (int k = 0; k < 4; ++k) {
      const double vkp = v[k][p];
      const double vkq = v[k][q];
      v[k][p] = c * vkp - s * vkq;
      v[k][q] = s * vkp + c * vkq;
    }
  }

  for (int i = 0; i < 4; ++i) d[i] = a[i][i];
}

LikelihoodModel estimate_likelihood_model(const Alignment& aln) {
  LikelihoodModel model;
  model.pi = estimate_frequencies(aln);
  if (aln.protein) return model;

  double pairs[4][4] = {};
  for (int site = 0; site < aln.sites; ++site) {
    int count[4] = {0, 0, 0, 0};
    for (int taxon = 0; taxon < aln.n; ++taxon) {
      const uint8_t state = aln.states[static_cast<size_t>(taxon) * aln.sites + site];
      if (state < 4) ++count[state];
    }
    for (int a = 0; a < 4; ++a) {
      for (int b = a + 1; b < 4; ++b) {
        pairs[a][b] += static_cast<double>(count[a]) * count[b];
      }
    }
  }

  double q[4][4] = {};
  for (int a = 0; a < 4; ++a) {
    for (int b = a + 1; b < 4; ++b) {
      const double r = (pairs[a][b] + 1.0) / (model.pi[a] * model.pi[b]);
      q[a][b] = r * model.pi[b];
      q[b][a] = r * model.pi[a];
    }
  }

  double expected_rate = 0.0;
  for (int a = 0; a < 4; ++a) {
    for (int b = 0; b < 4; ++b) {
      if (a != b) q[a][a] -= q[a][b];
    }
    expected_rate -= model.pi[a] * q[a][a];
  }
  expected_rate = std::max(expected_rate, 1.0e-12);

  double sym[4][4] = {};
  for (int a = 0; a < 4; ++a) {
    for (int b = 0; b < 4; ++b) {
      q[a][b] /= expected_rate;
      sym[a][b] = std::sqrt(model.pi[a]) * q[a][b] / std::sqrt(model.pi[b]);
    }
  }

  model.dna_gtr = true;
  jacobi_eigen4(sym, model.evec, model.eval);
  return model;
}

std::array<double, 16> dna_transition_matrix(const LikelihoodModel& model, double t) {
  std::array<double, 16> p{};
  for (int a = 0; a < 4; ++a) {
    double sum = 0.0;
    for (int b = 0; b < 4; ++b) {
      double x = 0.0;
      for (int k = 0; k < 4; ++k) {
        x += model.evec[a][k] * std::exp(model.eval[k] * t) * model.evec[b][k];
      }
      x *= std::sqrt(model.pi[b] / model.pi[a]);
      p[a * 4 + b] = std::max(0.0, x);
      sum += p[a * 4 + b];
    }
    sum = std::max(sum, 1.0e-100);
    for (int b = 0; b < 4; ++b) p[a * 4 + b] /= sum;
  }
  return p;
}

std::vector<int> postorder_from_root(const Adjacency& adj, int root,
                                     std::vector<int>& parent) {
  parent.assign(adj.size(), -2);
  std::vector<int> order;
  order.reserve(adj.size());
  parent[root] = -1;
  order.push_back(root);
  for (size_t i = 0; i < order.size(); ++i) {
    const int u = order[i];
    for (const Edge& e : adj[u]) {
      if (e.to == parent[u]) continue;
      parent[e.to] = u;
      order.push_back(e.to);
    }
  }
  std::reverse(order.begin(), order.end());
  return order;
}

double model_log_likelihood(const Alignment& aln, const Adjacency& adj, int root,
                            const LikelihoodModel& model) {
  static constexpr double rates[4] = {
      0.033387753, 0.251915917, 0.820268481, 2.894427849};

  const int node_count = static_cast<int>(adj.size());
  const int sites = aln.sites;
  const int symbols = aln.symbols;
  const int stride = sites * symbols;
  const std::vector<double>& pi = model.pi;
  const double beta = 1.0 / std::max(1.0e-9,
      1.0 - std::inner_product(pi.begin(), pi.end(), pi.begin(), 0.0));

  std::vector<int> parent;
  const std::vector<int> order = postorder_from_root(adj, root, parent);
  std::vector<double> partial(static_cast<size_t>(node_count) * stride, 1.0);
  std::vector<double> site_like(sites, 0.0);

  for (int leaf = 0; leaf < aln.n; ++leaf) {
    double* dst = partial.data() + static_cast<size_t>(leaf) * stride;
    const uint8_t* src = aln.states.data() + static_cast<size_t>(leaf) * sites;
    for (int site = 0; site < sites; ++site) {
      for (int s = 0; s < symbols; ++s) {
        dst[site * symbols + s] = (src[site] >= symbols || src[site] == s) ? 1.0 : 0.0;
      }
    }
  }

  for (double rate : rates) {
    for (int u : order) {
      if (u < aln.n) continue;
      double* out = partial.data() + static_cast<size_t>(u) * stride;
      for (int site = 0; site < sites; ++site) {
        double* o = out + site * symbols;
        for (int s = 0; s < symbols; ++s) o[s] = 1.0;
      }
      for (const Edge& e : adj[u]) {
        if (e.to == parent[u]) continue;
        const double* cp = partial.data() + static_cast<size_t>(e.to) * stride;
        if (model.dna_gtr) {
          const std::array<double, 16> p =
              dna_transition_matrix(model, rate * clean_length(e.len));
          for (int site = 0; site < sites; ++site) {
            const double* c = cp + site * 4;
            double* o = out + site * 4;
            for (int s = 0; s < 4; ++s) {
              o[s] *= p[s * 4 + 0] * c[0] + p[s * 4 + 1] * c[1] +
                      p[s * 4 + 2] * c[2] + p[s * 4 + 3] * c[3];
            }
          }
        } else {
          const double ex = std::exp(-beta * rate * clean_length(e.len));
          const double one_minus = 1.0 - ex;
          for (int site = 0; site < sites; ++site) {
            const double* c = cp + site * symbols;
            double* o = out + site * symbols;
            double dot = 0.0;
            for (int s = 0; s < symbols; ++s) dot += pi[s] * c[s];
            for (int s = 0; s < symbols; ++s) {
              o[s] *= ex * c[s] + one_minus * dot;
            }
          }
        }
      }
    }

    const double* rp = partial.data() + static_cast<size_t>(root) * stride;
    for (int site = 0; site < sites; ++site) {
      double like = 0.0;
      for (int s = 0; s < symbols; ++s) like += pi[s] * rp[site * symbols + s];
      site_like[site] += 0.25 * like;
    }
  }

  double log_l = 0.0;
  for (double like : site_like) log_l += std::log(std::max(like, 1.0e-300));
  return log_l;
}

double edge_length(const Adjacency& adj, int a, int b) {
  for (const Edge& e : adj[a]) {
    if (e.to == b) return e.len;
  }
  die("missing edge length");
}

int directed_message_id(const Adjacency& adj, int from, int to) {
  for (const Edge& e : adj[from]) {
    if (e.to == to) return e.msg;
  }
  die("missing directed parsimony message");
}

void replace_link(Adjacency& adj, int from, int old_to, int new_to, double len) {
  for (Edge& e : adj[from]) {
    if (e.to == old_to) {
      e.to = new_to;
      e.len = clean_length(len);
      return;
    }
  }
  die("NNI tried to replace a missing edge");
}

void set_edge_length(Adjacency& adj, int a, int b, double len) {
  len = clean_length(len);
  bool seen_a = false, seen_b = false;
  for (Edge& e : adj[a]) {
    if (e.to == b) {
      e.len = len;
      seen_a = true;
      break;
    }
  }
  for (Edge& e : adj[b]) {
    if (e.to == a) {
      e.len = len;
      seen_b = true;
      break;
    }
  }
  if (!seen_a || !seen_b) die("tried to resize a missing edge");
}

double optimize_branch_lengths(const Alignment& aln, Adjacency& adj, int root,
                               const LikelihoodModel& model, double current) {
  static constexpr double factors[] = {0.30, 0.55, 1.80, 3.20};
  static constexpr double fixed[] = {0.005, 0.02, 0.08, 0.25, 0.80};

  std::vector<std::pair<int, int>> edges;
  for (int u = 0; u < static_cast<int>(adj.size()); ++u) {
    for (const Edge& e : adj[u]) {
      if (u < e.to) edges.emplace_back(u, e.to);
    }
  }

  for (const auto& edge : edges) {
    const int a = edge.first;
    const int b = edge.second;
    const double original = edge_length(adj, a, b);
    double best_len = original;
    double best = current;

    for (double factor : factors) {
      set_edge_length(adj, a, b, original * factor);
      const double l = model_log_likelihood(aln, adj, root, model);
      if (l > best) {
        best = l;
        best_len = edge_length(adj, a, b);
      }
    }
    for (double len : fixed) {
      set_edge_length(adj, a, b, len);
      const double l = model_log_likelihood(aln, adj, root, model);
      if (l > best) {
        best = l;
        best_len = edge_length(adj, a, b);
      }
    }

    set_edge_length(adj, a, b, best_len);
    current = best;
  }
  return current;
}

void apply_nni_swap(Adjacency& adj, int u, int v, int x, int y) {
  const double len_x = edge_length(adj, u, x);
  const double len_y = edge_length(adj, v, y);
  replace_link(adj, u, x, y, len_y);
  replace_link(adj, y, v, u, len_y);
  replace_link(adj, v, y, x, len_x);
  replace_link(adj, x, u, v, len_x);
}

Adjacency nni_swap(const Adjacency& adj, int u, int v, int x, int y) {
  Adjacency out = adj;
  apply_nni_swap(out, u, v, x, y);
  return out;
}

int assign_message_ids(Adjacency& adj) {
  int id = 0;
  for (auto& edges : adj) {
    for (Edge& e : edges) e.msg = id++;
  }
  return id;
}

uint32_t observed_mask(const Alignment& aln, int leaf, int site) {
  const uint8_t state = aln.states[static_cast<size_t>(leaf) * aln.sites + site];
  if (state < aln.symbols) return uint32_t{1} << state;
  return uint32_t{1} << aln.symbols;
}

uint32_t combine_fitch(uint32_t a, uint32_t b, int& score) {
  const uint32_t both = a & b;
  if (both) return both;
  ++score;
  return a | b;
}

std::vector<uint32_t> fitch_messages(const Alignment& aln, Adjacency& adj, int root) {
  const int directed_edges = assign_message_ids(adj);
  std::vector<int> parent;
  const std::vector<int> postorder = postorder_from_root(adj, root, parent);
  std::vector<int> preorder = postorder;
  std::reverse(preorder.begin(), preorder.end());

  std::vector<uint32_t> msg(static_cast<size_t>(directed_edges) * aln.sites);

  auto fill_message = [&](int from, int to, uint32_t* out) {
    if (from < aln.n) {
      for (int site = 0; site < aln.sites; ++site) {
        out[site] = observed_mask(aln, from, site);
      }
      return;
    }

    for (int site = 0; site < aln.sites; ++site) {
      bool first = true;
      uint32_t mask = 0;
      int ignored_score = 0;
      for (const Edge& e : adj[from]) {
        if (e.to == to) continue;
        const uint32_t* incoming =
            msg.data() + static_cast<size_t>(directed_message_id(adj, e.to, from)) * aln.sites;
        if (first) {
          mask = incoming[site];
          first = false;
        } else {
          mask = combine_fitch(mask, incoming[site], ignored_score);
        }
      }
      out[site] = first ? ((uint32_t{1} << (aln.symbols + 1)) - 1) : mask;
    }
  };

  for (int from : postorder) {
    if (parent[from] >= 0) {
      uint32_t* out = msg.data() +
          static_cast<size_t>(directed_message_id(adj, from, parent[from])) * aln.sites;
      fill_message(from, parent[from], out);
    }
  }

  for (int from : preorder) {
    for (const Edge& e : adj[from]) {
      if (e.to == parent[from]) continue;
      uint32_t* out = msg.data() +
          static_cast<size_t>(directed_message_id(adj, from, e.to)) * aln.sites;
      fill_message(from, e.to, out);
    }
  }

  return msg;
}

int local_fitch_cost(uint32_t a, uint32_t b, uint32_t c, uint32_t d) {
  int score = 0;
  const uint32_t ab = combine_fitch(a, b, score);
  const uint32_t cd = combine_fitch(c, d, score);
  combine_fitch(ab, cd, score);
  return score;
}

void parsimony_nni_polish(const Alignment& aln, Adjacency& adj, int root) {
  if (aln.n < 4 || static_cast<long long>(adj.size()) * aln.sites > 140000000LL) return;

  const int passes = 6;
  for (int pass = 0; pass < passes; ++pass) {
    std::vector<uint32_t> msg = fitch_messages(aln, adj, root);

    std::vector<NniMove> moves;
    for (int u = aln.n; u < static_cast<int>(adj.size()); ++u) {
      for (const Edge& center : adj[u]) {
        const int v = center.to;
        if (v < aln.n || u >= v) continue;

        std::vector<int> nu, nv;
        for (const Edge& e : adj[u]) if (e.to != v) nu.push_back(e.to);
        for (const Edge& e : adj[v]) if (e.to != u) nv.push_back(e.to);
        if (nu.size() != 2 || nv.size() != 2) continue;

        const uint32_t* a = msg.data() +
            static_cast<size_t>(directed_message_id(adj, nu[0], u)) * aln.sites;
        const uint32_t* b = msg.data() +
            static_cast<size_t>(directed_message_id(adj, nu[1], u)) * aln.sites;
        const uint32_t* c = msg.data() +
            static_cast<size_t>(directed_message_id(adj, nv[0], v)) * aln.sites;
        const uint32_t* d = msg.data() +
            static_cast<size_t>(directed_message_id(adj, nv[1], v)) * aln.sites;

        int delta_ac = 0;
        int delta_ad = 0;
        for (int site = 0; site < aln.sites; ++site) {
          const int current = local_fitch_cost(a[site], b[site], c[site], d[site]);
          delta_ac += local_fitch_cost(a[site], c[site], b[site], d[site]) - current;
          delta_ad += local_fitch_cost(a[site], d[site], b[site], c[site]) - current;
        }

        if (delta_ac < 0) {
          moves.push_back(NniMove{static_cast<double>(delta_ac), u, v, nu[1], nv[0]});
        }
        if (delta_ad < 0) {
          moves.push_back(NniMove{static_cast<double>(delta_ad), u, v, nu[1], nv[1]});
        }
      }
    }

    if (moves.empty()) break;
    std::sort(moves.begin(), moves.end(),
              [](const NniMove& a, const NniMove& b) { return a.delta < b.delta; });

    if (aln.n <= 128) {
      const NniMove& move = moves.front();
      apply_nni_swap(adj, move.u, move.v, move.x, move.y);
      continue;
    }

    int applied = 0;
    std::vector<char> touched(adj.size(), 0);
    for (const NniMove& move : moves) {
      if (touched[move.u] || touched[move.v] ||
          touched[move.x] || touched[move.y]) {
        continue;
      }
      apply_nni_swap(adj, move.u, move.v, move.x, move.y);
      touched[move.u] = touched[move.v] = touched[move.x] = touched[move.y] = 1;
      ++applied;
    }
    if (applied == 0) break;
  }
}

void fill_ml_message(const Alignment& aln, const Adjacency& adj,
                     const LikelihoodModel& model, int from, int to,
                     double len, const std::vector<float>& msg, float* out) {
  const int symbols = aln.symbols;
  std::array<double, 16> dna_p{};
  double f81_ex = 0.0;
  if (model.dna_gtr) {
    dna_p = dna_transition_matrix(model, clean_length(len));
  } else {
    const double beta = 1.0 / std::max(1.0e-9,
        1.0 - std::inner_product(model.pi.begin(), model.pi.end(), model.pi.begin(), 0.0));
    f81_ex = std::exp(-beta * clean_length(len));
  }

  for (int site = 0; site < aln.sites; ++site) {
    double partial[20];
    if (from < aln.n) {
      const uint8_t state = aln.states[static_cast<size_t>(from) * aln.sites + site];
      for (int s = 0; s < symbols; ++s) partial[s] =
          (state >= symbols || state == s) ? 1.0 : 0.0;
    } else {
      for (int s = 0; s < symbols; ++s) partial[s] = 1.0;
      for (const Edge& e : adj[from]) {
        if (e.to == to) continue;
        const float* incoming = msg.data() +
            static_cast<size_t>(directed_message_id(adj, e.to, from)) * aln.sites * symbols +
            static_cast<size_t>(site) * symbols;
        for (int s = 0; s < symbols; ++s) partial[s] *= incoming[s];
      }
    }

    double values[20];
    double vmax = 0.0;
    if (model.dna_gtr) {
      for (int s = 0; s < 4; ++s) {
        values[s] = dna_p[s * 4 + 0] * partial[0] +
                    dna_p[s * 4 + 1] * partial[1] +
                    dna_p[s * 4 + 2] * partial[2] +
                    dna_p[s * 4 + 3] * partial[3];
        vmax = std::max(vmax, values[s]);
      }
    } else {
      const double one_minus = 1.0 - f81_ex;
      double dot = 0.0;
      for (int s = 0; s < symbols; ++s) dot += model.pi[s] * partial[s];
      for (int s = 0; s < symbols; ++s) {
        values[s] = f81_ex * partial[s] + one_minus * dot;
        vmax = std::max(vmax, values[s]);
      }
    }

    vmax = std::max(vmax, 1.0e-30);
    for (int s = 0; s < symbols; ++s) out[site * symbols + s] =
        static_cast<float>(values[s] / vmax);
  }
}

std::vector<float> ml_messages(const Alignment& aln, Adjacency& adj, int root,
                               const LikelihoodModel& model) {
  const int directed_edges = assign_message_ids(adj);
  std::vector<int> parent;
  const std::vector<int> postorder = postorder_from_root(adj, root, parent);
  std::vector<int> preorder = postorder;
  std::reverse(preorder.begin(), preorder.end());

  std::vector<float> msg(static_cast<size_t>(directed_edges) * aln.sites * aln.symbols);

  for (int from : postorder) {
    if (parent[from] >= 0) {
      float* out = msg.data() +
          static_cast<size_t>(directed_message_id(adj, from, parent[from])) *
          aln.sites * aln.symbols;
      fill_ml_message(aln, adj, model, from, parent[from],
                      edge_length(adj, from, parent[from]), msg, out);
    }
  }

  for (int from : preorder) {
    for (const Edge& e : adj[from]) {
      if (e.to == parent[from]) continue;
      float* out = msg.data() +
          static_cast<size_t>(directed_message_id(adj, from, e.to)) *
          aln.sites * aln.symbols;
      fill_ml_message(aln, adj, model, from, e.to, e.len, msg, out);
    }
  }

  return msg;
}

double local_ml_loglike(const Alignment& aln, const LikelihoodModel& model,
                        const float* a, const float* b,
                        const float* c, const float* d, double center_len) {
  const int symbols = aln.symbols;
  std::array<double, 16> dna_p{};
  double f81_ex = 0.0;
  if (model.dna_gtr) {
    dna_p = dna_transition_matrix(model, clean_length(center_len));
  } else {
    const double beta = 1.0 / std::max(1.0e-9,
        1.0 - std::inner_product(model.pi.begin(), model.pi.end(), model.pi.begin(), 0.0));
    f81_ex = std::exp(-beta * clean_length(center_len));
  }

  double log_l = 0.0;
  for (int site = 0; site < aln.sites; ++site) {
    const float* aa = a + static_cast<size_t>(site) * symbols;
    const float* bb = b + static_cast<size_t>(site) * symbols;
    const float* cc = c + static_cast<size_t>(site) * symbols;
    const float* dd = d + static_cast<size_t>(site) * symbols;
    double like = 0.0;

    if (model.dna_gtr) {
      double right[4];
      for (int s = 0; s < 4; ++s) right[s] = cc[s] * dd[s];
      for (int x = 0; x < 4; ++x) {
        const double left = aa[x] * bb[x];
        const double across = dna_p[x * 4 + 0] * right[0] +
                              dna_p[x * 4 + 1] * right[1] +
                              dna_p[x * 4 + 2] * right[2] +
                              dna_p[x * 4 + 3] * right[3];
        like += model.pi[x] * left * across;
      }
    } else {
      double right[20];
      double dot = 0.0;
      for (int s = 0; s < symbols; ++s) {
        right[s] = cc[s] * dd[s];
        dot += model.pi[s] * right[s];
      }
      const double one_minus = 1.0 - f81_ex;
      for (int s = 0; s < symbols; ++s) {
        const double across = f81_ex * right[s] + one_minus * dot;
        like += model.pi[s] * aa[s] * bb[s] * across;
      }
    }

    log_l += std::log(std::max(like, 1.0e-30));
  }
  return log_l;
}

void ml_nni_polish(const Alignment& aln, Adjacency& adj, int root) {
  const long long values = static_cast<long long>(4 * aln.n) * aln.sites * aln.symbols;
  if (aln.n < 4 || values > 1800000000LL) return;

  const LikelihoodModel model = estimate_likelihood_model(aln);
  const int passes = aln.n <= 128 ? 2 : 1;
  for (int pass = 0; pass < passes; ++pass) {
    std::vector<float> msg = ml_messages(aln, adj, root, model);

    std::vector<NniMove> moves;
    for (int u = aln.n; u < static_cast<int>(adj.size()); ++u) {
      for (const Edge& center : adj[u]) {
        const int v = center.to;
        if (v < aln.n || u >= v) continue;

        std::vector<int> nu, nv;
        for (const Edge& e : adj[u]) if (e.to != v) nu.push_back(e.to);
        for (const Edge& e : adj[v]) if (e.to != u) nv.push_back(e.to);
        if (nu.size() != 2 || nv.size() != 2) continue;

        const float* a = msg.data() +
            static_cast<size_t>(directed_message_id(adj, nu[0], u)) * aln.sites * aln.symbols;
        const float* b = msg.data() +
            static_cast<size_t>(directed_message_id(adj, nu[1], u)) * aln.sites * aln.symbols;
        const float* c = msg.data() +
            static_cast<size_t>(directed_message_id(adj, nv[0], v)) * aln.sites * aln.symbols;
        const float* d = msg.data() +
            static_cast<size_t>(directed_message_id(adj, nv[1], v)) * aln.sites * aln.symbols;

        const double center_len = center.len;
        const double current = local_ml_loglike(aln, model, a, b, c, d, center_len);
        const double delta_ac =
            local_ml_loglike(aln, model, a, c, b, d, center_len) - current;
        if (delta_ac > 1.0e-7) {
          moves.push_back(NniMove{delta_ac, u, v, nu[1], nv[0]});
        }

        const double delta_ad =
            local_ml_loglike(aln, model, a, d, b, c, center_len) - current;
        if (delta_ad > 1.0e-7) {
          moves.push_back(NniMove{delta_ad, u, v, nu[1], nv[1]});
        }
      }
    }

    if (moves.empty()) break;
    std::sort(moves.begin(), moves.end(),
              [](const NniMove& a, const NniMove& b) { return a.delta > b.delta; });

    if (aln.n <= 128) {
      const NniMove& move = moves.front();
      apply_nni_swap(adj, move.u, move.v, move.x, move.y);
      continue;
    }

    int applied = 0;
    std::vector<char> touched(adj.size(), 0);
    for (const NniMove& move : moves) {
      if (touched[move.u] || touched[move.v] ||
          touched[move.x] || touched[move.y]) {
        continue;
      }
      apply_nni_swap(adj, move.u, move.v, move.x, move.y);
      touched[move.u] = touched[move.v] = touched[move.x] = touched[move.y] = 1;
      ++applied;
    }
    if (applied == 0) break;
  }
}

void likelihood_nni_polish(const Alignment& aln, Adjacency& adj, int root) {
  if (aln.n < 4 || aln.n > 128) return;
  if (static_cast<long long>(aln.n) * aln.sites * aln.symbols > 4000000LL) return;

  const LikelihoodModel model = estimate_likelihood_model(aln);
  double current = model_log_likelihood(aln, adj, root, model);
  current = optimize_branch_lengths(aln, adj, root, model, current);
  const int passes = aln.protein ? 2 : 6;

  for (int pass = 0; pass < passes; ++pass) {
    double best = current + 1.0e-6;
    Adjacency best_adj;

    for (int u = aln.n; u < static_cast<int>(adj.size()); ++u) {
      for (const Edge& center : adj[u]) {
        const int v = center.to;
        if (v < aln.n || u >= v) continue;

        std::vector<int> nu, nv;
        for (const Edge& e : adj[u]) {
          if (e.to != v) nu.push_back(e.to);
        }
        for (const Edge& e : adj[v]) {
          if (e.to != u) nv.push_back(e.to);
        }
        if (nu.size() != 2 || nv.size() != 2) continue;

        Adjacency cand = nni_swap(adj, u, v, nu[0], nv[0]);
        double l = model_log_likelihood(aln, cand, root, model);
        if (l > best) {
          best = l;
          best_adj = std::move(cand);
        }

        cand = nni_swap(adj, u, v, nu[0], nv[1]);
        l = model_log_likelihood(aln, cand, root, model);
        if (l > best) {
          best = l;
          best_adj = std::move(cand);
        }
      }
    }

    if (best_adj.empty()) break;
    adj = std::move(best_adj);
    current = optimize_branch_lengths(aln, adj, root, model, best);
  }
}

std::string render_adjacency_subtree(int node_id, int parent,
                                     const Adjacency& adj,
                                     const std::vector<std::string>& names) {
  if (node_id < static_cast<int>(names.size())) return quote_newick_label(names[node_id]);

  std::string out = "(";
  bool first = true;
  for (const Edge& e : adj[node_id]) {
    if (e.to == parent) continue;
    if (!first) out += ",";
    first = false;
    out += render_adjacency_subtree(e.to, node_id, adj, names);
    out += ":";
    out += format_len(e.len);
  }
  out += ")";
  return out;
}

void write_tree(const Alignment& aln, const Adjacency& adj, int root,
                const std::string& path) {
  std::ofstream out(path);
  if (!out) die("cannot open output Newick: " + path);

  if (aln.n == 1) {
    out << quote_newick_label(aln.names[0]) << ";\n";
  } else if (aln.n == 2) {
    out << "(" << quote_newick_label(aln.names[0]) << ":" << format_len(0.1)
        << "," << quote_newick_label(aln.names[1]) << ":" << format_len(0.1)
        << ");\n";
  } else {
    out << render_adjacency_subtree(root, -1, adj, aln.names) << ";\n";
  }
  if (!out) die("failed while writing output Newick: " + path);
}

}  // namespace

int main(int argc, char** argv) {
  Options opt = parse_args(argc, argv);
#ifdef _OPENMP
  omp_set_num_threads(opt.threads);
  omp_set_dynamic(0);
#endif

  Alignment aln = read_fasta(opt.msa_path);
  int root_a = 0, root_b = 1, root_c = 2;
  double len_a = 0.1, len_b = 0.1, len_c = 0.1;
  std::vector<Node> nodes = dynamic_neighbor_joining(aln, opt.threads,
                                                     root_a, root_b, root_c,
                                                     len_a, len_b, len_c);
  Adjacency adj;
  int root = 0;
  if (aln.n > 2) {
    root = 2 * aln.n - 3;
    adj = build_adjacency(aln.n, nodes, root_a, root_b, root_c, len_a, len_b, len_c);
    parsimony_nni_polish(aln, adj, root);
    ml_nni_polish(aln, adj, root);
    likelihood_nni_polish(aln, adj, root);
  }
  write_tree(aln, adj, root, opt.out_path);
  return 0;
}
