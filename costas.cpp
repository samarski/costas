#include <cstring>
#include <iostream>
#include <chrono>
#include <iomanip>
#include <vector> 
#include <utility>
#include <cstdint>
#include <string>

// q = p^n must satisfy q <= MAXQ, since the differences are stored as bits of a 64-bit mask
constexpr unsigned int MAXQ = 64;

int permutation[MAXQ];
long long counter;
long long nodes;

typedef std::uint64_t inj_map;
inj_map inj[MAXQ];
inj_map changes[MAXQ][MAXQ];

int difference[MAXQ][MAXQ];
bool print_permutations = false;
bool use_phi_reduction = true;
bool coprime_position[MAXQ];

void print(const int* perm, unsigned int upto) {
    std::cout << "(";
    for (unsigned int k = 0; k <= upto; k++) {
        std::cout << std::setw(2) << perm[k];
        std::cout << ((k == upto) ? ')' : ',');
    }
    std::cout << std::endl;
}

bool injective_so_far(unsigned int level, const unsigned int upto) {

    auto to = level;

    for (unsigned int k = 1; k <= to; k++) {
        int poz = difference[permutation[level]][permutation[level - k]];

        if (inj[k] & ((inj_map)1 << (unsigned int)poz))
            return false;
    }

    inj_map* __restrict chg = changes[level];
    inj_map* __restrict src = inj;
    for (unsigned int j = 1; j <= level; j++)
        chg[j] = src[j];

    for (unsigned int k = 1; k <= to; k++) {
        int poz = difference[permutation[level]][permutation[level-k]];
        inj[k] |= ((inj_map)1 << (unsigned int)poz);
    }

    if (level == upto) {
        // we have to check all other cases
        for (unsigned int k = 1; k <= level; k++) {
            unsigned int offset = (upto+1) - k; 
            inj_map mask = 0;
            
            for (unsigned int i = 0; i < k; i++) {
                int poz = difference[permutation[i]][permutation[i+offset]];
                mask |= (inj_map)1 << (unsigned int)poz;
            }

            if (inj[k] & mask) {
                inj_map* __restrict dst = inj;
                for (unsigned int j = 1; j <= level; j++)
                    dst[j] = chg[j];

                return false;
            }

            inj[k] |= mask;
        }
    }

    return true;
}

void find_next(unsigned int level, unsigned int upto) {

    unsigned int k = level;
    do {
        std::swap(permutation[level], permutation[k]);

        if (use_phi_reduction && coprime_position[level] && permutation[level] < permutation[1]) {
            std::swap(permutation[level], permutation[k]);
            continue;
        }

        if (injective_so_far(level, upto)) {
            nodes++;

            if (level == upto) {
                counter++;
                if (print_permutations)
                    print(permutation, upto);
            }
            else {
                find_next(level+1, upto);
            }

            inj_map* __restrict izm = changes[level];
            for (unsigned int j = 1; j <= level; j++)
                inj[j] = izm[j];
        }

        std::swap(permutation[level], permutation[k]);

    } while (++k <= upto);
}

using FieldDescription = struct {
    unsigned int p;
    unsigned int n;
    std::vector<unsigned int> partial;
};

void prepare_difference_table(FieldDescription& fd) {

    unsigned int p = 1;
    for (unsigned int i = 1; i <= fd.n; i++)
        p *= fd.p;

    for (unsigned int i = 0; i < p; i++) {
       for (unsigned int j = 0; j < p; j++) {
            int result = 0;
            int tp = p;
            for (unsigned int k = 1; k <= fd.n; k++) {
                tp = tp / fd.p;
                int ti = (i / tp) % fd.p;
                int tj = (j / tp) % fd.p;
                int tr = ti - tj;
                if (tr < 0)
                    tr += fd.p;

                result = result * fd.p + tr;
            }

            difference[i][j] = result;
        }
    }
}


void find(FieldDescription& fd) {

    prepare_difference_table(fd);

    unsigned int p = 1;
    for (unsigned int i = 1; i <= fd.n; i++)
        p *= fd.p;

    for (unsigned int i = 0; i <= p-1; i++) {
        permutation[i] = i+1;
    }

    for (unsigned int k = 1; k <= p-2; k++) {
        // for all k we have \alpha^k (0) - 0 = 0
        inj[k] = 1;
    }

    // partial[0] should always be 1
    for (unsigned int level = 1; level < fd.partial.size(); level++) {
        std::swap(permutation[level], permutation[fd.partial[level]-1]);
    }

    for (unsigned int level = 1; level < fd.partial.size(); level++) {
        for (unsigned int k = 1; k <= level; k++) { 
            int res = difference[permutation[level]][permutation[level-k]];
            inj[k] |= ((inj_map)1 << (unsigned int)res);
        }
    }

    int phi = 0;
    for (unsigned int t = 1; t <= p-2; t++) {
        int a = t, b = p-1;
        while (b) { int r = a % b; a = b; b = r; }
        coprime_position[t] = (a == 1) && (t > 1);
        if (a == 1)
            phi++;
    }

    counter = 0;
    nodes = 0;

    // a given partial prefix must itself respect the reduction
    bool prefix_ok = true;
    if (use_phi_reduction)
        for (unsigned int level = 2; level < fd.partial.size(); level++)
            if (coprime_position[level] && permutation[level] < permutation[1])
                prefix_ok = false;

    auto start = std::chrono::high_resolution_clock::now();
    if (prefix_ok)
        find_next(fd.partial.empty() ? 1 : fd.partial.size(), p-2);
    auto end = std::chrono::high_resolution_clock::now();

    long long total = use_phi_reduction ? counter * phi : counter;

    std::cout << "Total count: " << total
              << " (" << nodes << " nodes, "
              << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count()
              << " ms)" << std::endl;
}


int main(int argc, char* argv[]) {
    using namespace std::chrono;

    std::vector<std::pair<unsigned int, unsigned int>> selected;

    for (int i = 1; i < argc; i++) {
        std::string arg = argv[i];
        if (arg == "--no-reduction")
            use_phi_reduction = false;
        else if (arg.rfind("--q=", 0) == 0) {
            // --q=31 or --q=32: run only this field
            unsigned int q = std::stoul(arg.substr(4)), p = 2;
            while (q % p) p++;
            unsigned int n = 0, r = q;
            while (r % p == 0) { r /= p; n++; }
            if (r != 1 || q < 3 || q > MAXQ) {
                std::cerr << "q must be a prime power with 3 <= q <= " << MAXQ << std::endl;
                return 1;
            }
            selected.push_back({p, n});
        }
    }

    if (!use_phi_reduction)
        for (int i = 1; i < argc; i++)
            if (std::string(argv[i]) == "--print-permutations")
                print_permutations = true; // only if --no-reduction is set

    auto start = high_resolution_clock::now();

    auto listOfFields = std::vector<std::pair<unsigned int, unsigned int>>{
        {3,1},
        {2,2},
        {5,1},
        {7,1},
        {2,3},
        {3,2},
        {11,1},
        {13,1},
        {2,4},
        {17,1},
        {19,1},
        {23,1},
        {5,2},
        {3,3},
        {29,1}
    };

    if (!selected.empty())
        listOfFields = selected;

    for (auto& f: listOfFields) {
        std::cout << "p=" << f.first << ", n=" << f.second << ": ";
        if (print_permutations)
            std::cout << std::endl;
        auto fd = FieldDescription{f.first, f.second, std::vector<unsigned int>{}};
        find(fd);
    }
    
    auto end = high_resolution_clock::now();
    auto duration = duration_cast<milliseconds>(end - start);

    std::cout << "Execution time: "
              << duration.count()
              << " ms" << std::endl;

    return 0;
}

