//get them 1e18
// https://codeforces.com/blog/entry/54472?#comment-385126
typedef unsigned long long ull;
typedef __uint128_t u128;
 
ull mulmod(ull a, ull b, ull m) { return (u128)a * b % m; }
 
ull powmod(ull a, ull e, ull m) {
    ull r = 1;
    a %= m;
    while (e) {
        if (e & 1) r = mulmod(r, a, m);
        a = mulmod(a, a, m);
        e >>= 1;
    }
    return r;
}
 
bool isPrimeMR(ull n) {
    if (n < 2) return false;
    for (ull p : {2ULL, 3ULL, 5ULL, 7ULL, 11ULL, 13ULL, 17ULL, 19ULL, 23ULL, 29ULL, 31ULL, 37ULL}) {
        if (n % p == 0) return n == p;
    }
    ull d = n - 1;
    int s = 0;
    while ((d & 1) == 0) d >>= 1, s++;
    for (ull a : {2ULL, 3ULL, 5ULL, 7ULL, 11ULL, 13ULL, 17ULL, 19ULL, 23ULL, 29ULL, 31ULL, 37ULL}) {
        ull x = powmod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int i = 1; i < s; i++) {
            x = mulmod(x, x, n);
            if (x == n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}
 
mt19937_64 rng(chrono::steady_clock::now().time_since_epoch().count());
 
ull rho(ull n) {
    if (n % 2 == 0) return 2;
    while (true) {
        ull c = rng() % (n - 1) + 1;
        ull x = rng() % n, y = x, d = 1;
        auto f = [&](ull v) { return (mulmod(v, v, n) + c) % n; };
        while (d == 1) {
            x = f(x);
            y = f(f(y));
            d = std::gcd(x > y ? x - y : y - x, n);
        }
        if (d != n) return d;
    }
}
 
void factorize(ull n, map<int,int> &res) {
    if (n == 1) return;
    if (isPrimeMR(n)) { res[n]++; return; }
    ull d = rho(n);
    factorize(d, res);
    factorize(n / d, res);
}
 
// factorization of n (n up to ~1e18), using Pollard rho
map<int,int> getPrimeFactors(int n) {
    map<int,int> factors;
    // strip small primes first so rho only sees big composites
    for (int p = 2; p < 1000 && p * p <= n; p++) {
        while (n % p == 0) factors[p]++, n /= p;
    }
    factorize(n, factors);
    return factors;
}
 
vector<int> getDivisorsFromFactors(const map<int, int>& factors) {
    vector<int> divisors = {1};
    for (const auto& [prime, exp] : factors) {
        int sz = divisors.size();
        int pw = 1;
        for (int e = 1; e <= exp; e++) {
            pw *= prime;
            for (int i = 0; i < sz; i++) {
                divisors.push_back(divisors[i] * pw);
            }
        }
    }
    sort(divisors.begin(), divisors.end());
    return divisors;
}

//get them 1e12
std::vector<long long> divisors(long long n) {
    if (n <= 0) return {};
    std::vector<long long> lo, hi;
    for (long long d = 1; d * d <= n; ++d) {
        if (n % d == 0) {
            lo.push_back(d);
            if (d != n / d) hi.push_back(n / d);
        }
    }
    lo.insert(lo.end(), hi.rbegin(), hi.rend());
    return lo;
}

//count them 1e18
static bool is_prime(long long n) {
    if (n < 2) return false;
    for (long long p : {2LL, 3LL, 5LL, 7LL, 11LL, 13LL, 17LL, 19LL,
                        23LL, 29LL, 31LL, 37LL}) {
        if (n % p == 0) return n == p;
    }
    long long d = n - 1; int s = 0;
    while (!(d & 1)) { d >>= 1; ++s; }
    for (long long a : {2LL, 3LL, 5LL, 7LL, 11LL, 13LL, 17LL, 19LL,
                        23LL, 29LL, 31LL, 37LL}) {
        __int128 x = 1, b = a % n;
        for (long long e = d; e; e >>= 1, b = b * b % n)
            if (e & 1) x = x * b % n;
        if (x == 1 || x == n - 1) continue;
        bool ok = false;
        for (int r = 1; r < s; ++r) {
            x = x * x % n;
            if (x == n - 1) { ok = true; break; }
        }
        if (!ok) return false;
    }
    return true;
}

long long numberOfDivisors(long long n) {
    if (n <= 0) return 0;
    long long ans = 1;
    for (long long p = 2; p * p * p <= n; ++p) {
        if (n % p == 0) {
            int c = 0;
            while (n % p == 0) { n /= p; ++c; }
            ans *= (c + 1);
        }
    }
    if (n == 1) return ans;
    long long r = std::llround(std::sqrtl((long double)n));
    while ((__int128)r * r > n)      --r;
    while ((__int128)(r + 1) * (r + 1) <= n) ++r;
    if ((__int128)r * r == n) return ans * 3;   // n = p²
    if (is_prime(n))          return ans * 2;   // n = p
    return ans * 4;                              // n = p·q
}
