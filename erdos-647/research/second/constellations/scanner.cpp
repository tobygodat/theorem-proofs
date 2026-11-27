#include "checker.hpp"

int main(int argc, char **argv) {
    if (argc != 3) {
        std::cerr << "usage: scanner columns|numbers MAX_BAD < input\n";
        return 2;
    }
    Checker checker(std::stoi(argv[2]));
    std::string mode = argv[1], number;
    while (std::cin >> number) {
        mpz_class core(number);
        if (mode == "numbers") {
            checker.check(core, 0);
            continue;
        }
        if (mode != "columns")
            throw std::invalid_argument("unknown mode");
        std::array<mpz_class, 4> col;
        int stop = 0;
        for (int j = 0; j < 4; ++j) {
            std::string hex;
            if (!(std::cin >> hex) || col[j].set_str(hex, 16) != 0)
                throw std::invalid_argument("bad column");
            if (col[j] != 0)
                stop = std::max(stop, int(mpz_sizeinbase(col[j].get_mpz_t(), 2)) + 4 - j);
        }
        for (int s = 3; s < stop; ++s) {
            Mask anchor = 0;
            for (int i = 0; i < 14; ++i) {
                int k = i < 13 ? original[i] : 16, a = __builtin_ctz(unsigned(k)), m = k >> a;
                auto j = std::find(oddcols.begin(), oddcols.end(), m) - oddcols.begin();
                if (s >= a && mpz_tstbit(col[j].get_mpz_t(), s - a))
                    anchor |= 1u << i;
            }
            if (anchor)
                checker.check(core << s, anchor);
        }
    }
    if (!std::cin.eof())
        throw std::invalid_argument("malformed input");
    checker.report();
}
