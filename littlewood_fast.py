import sympy as sp
from itertools import product
from collections import Counter
from collections import defaultdict
import os

# Global dictionary for cached results
cached_results = {}

def load_cached_results (filename="results.txt"):
    global cached_results
    if not os.path.exists(filename):
        return
    with open(filename, 'r') as file:
        for line in file:
            line = line.strip()
            if not line or not line.startswith("k="):
                continue
            try:
                parts = line.split(",")
                k = int(parts[0].split("=")[1].strip())
                n = int(parts[1].split("=")[1].strip())
                result = int(parts[2].split(":")[1].strip())
                if k not in cached_results:
                    cached_results[k] = {}
                cached_results[k][n] = result
            except Exception as e:
                print(f"Warning: failed to parse line: {line}. Error: {e}")

max_n = [0]*10

cache_ended = False

def f_fast(n, k, use_cache=False):
    """
    Count the same quantity as before, but in O(k·n·states + sum(u_s^2))
    rather than O((n^k)^2).
    """
    global max_n
    global cache_ended
    if use_cache:
        if k in cached_results and n in cached_results[k]:
            max_n[k] = max(max_n[k],n)
            return cached_results[k][n]
        else:
            if not cache_ended: 
                print('cache end')
                cache_ended = True
            exit 

    # 1) Build counts_by_sum: sum -> { parity_mask -> count }
    counts_by_sum = {0: {0: 1}}
    for _ in range(k):
        next_cbs = defaultdict(lambda: defaultdict(int))
        for s, mask_dict in counts_by_sum.items():
            for mask, cnt in mask_dict.items():
                # extend each partial k-tuple by one more value v in 1..n
                for v in range(n):
                    new_sum  = s + (v + 1)
                    new_mask = mask ^ (1 << v)
                    next_cbs[new_sum][new_mask] += cnt
        counts_by_sum = next_cbs

    # 2) For each sum-class, XOR‑convolve its mask-table with itself
    counts_global = defaultdict(int)
    for mask_dict in counts_by_sum.values():
        items = list(mask_dict.items())
        for m1, c1 in items:
            for m2, c2 in items:
                counts_global[m1 ^ m2] += c1 * c2

    # 3) Finally sum up v^2
    return sum(v * v for v in counts_global.values())


# parameters
def find_quasi_polynomials(k, nmax_amount_for_each_mod: int = None, initial_n_value=0, modulus=2, indices = None,use_cache=False):
    """
    Find the quasi-polynomial modulo modulus components for f(n)
    up to n = nmax_amount_for_each_mod*modulus+(modulus-1)
    """
    if nmax_amount_for_each_mod is None: 
        nmax_amount_for_each_mod = 2*k+1
    if indices is None: 
        indices = [i for i in range(modulus)]
    
    m = sp.symbols('m')
    # collect points
    pairs = [[] for _ in range(modulus)]
    x_vals = [[] for _ in range(modulus)]
    for i in indices:
        for n in range(initial_n_value, nmax_amount_for_each_mod+initial_n_value):
            # print(i,n,nmax_amount_for_each_mod+initial_n_value-1)
            val = f_fast(i+n*modulus, k, use_cache=use_cache)
            x_vals[i].append(i+n*modulus)
            pairs[i].append(val)
            
    # interpolate
    return [sp.interpolate(list(zip(x_vals[i], pairs[i])), m) for i in indices]

def check_code(k,nmax_amount_for_each_mod_1: int = None, nmax_amount_for_each_mod_2: int = None, initial_n_value1=0, initial_n_value2=0, modulus=2, 
    indices = None, use_cache=False):
    if indices is None: 
        indices = [i for i in range(modulus)]
    if nmax_amount_for_each_mod_1 is None: 
        nmax_amount_for_each_mod_1 = 2*k+1 
    if nmax_amount_for_each_mod_2 is None: 
        nmax_amount_for_each_mod_2 = 2*k+1 
    
    if not (nmax_amount_for_each_mod_1 >= 2*k+1):
        print(f"Value for nmax_amount_for_each_mod_1 was given to be {nmax_amount_for_each_mod_1} but a value at least {2*k+1} was expected")
        print(f"Computation proceeding anyway")
    if not (nmax_amount_for_each_mod_2 >= 2*k+1):
        print(f"Value for nmax_amount_for_each_mod_2 was given to be {nmax_amount_for_each_mod_2} but a value at least {2*k+1} was expected")
        print(f"Computation proceeding anyway")

    print(f"Checking at k={k}, nmax_amount_for_each_mod={nmax_amount_for_each_mod_1}, initial_n_value={initial_n_value1}")
    P1 = find_quasi_polynomials(k, nmax_amount_for_each_mod=nmax_amount_for_each_mod_1, initial_n_value=initial_n_value1, modulus=modulus, 
                                indices = indices, use_cache=use_cache)
    # print(*P1)
    for i in range(len(indices)):
        print(f"For k={k}, P(m) = {P1[i]} assuming m = {indices[i]} mod {modulus}")
    print("-----------------------------------------------------")
    print("-----------------------------------------------------")
    print(f"Checking at k={k}, nmax_amount_for_each_mod={nmax_amount_for_each_mod_2}, initial_n_value={initial_n_value2}")
    P2 = find_quasi_polynomials(k, nmax_amount_for_each_mod=nmax_amount_for_each_mod_2, initial_n_value=initial_n_value2, modulus=modulus, 
                                indices = indices, use_cache=use_cache)
    for i in range(len(indices)):
        print(f"For k={k}, P(m) = {P2[i]} assuming m = {indices[i]} mod {modulus}")
    
    list_successes = []
    list_failures = []
    for i in range(len(indices)):
        if P1[i]== P2[i]:
            list_successes.append(indices[i])
        else:
            list_failures.append(indices[i])
    print(f"Successes: {list_successes}")
    print(f"Failures: {list_failures}")
    print("-------------------")
    if len(list_failures)==0:
        print("Computations fully agree.")
    else:
        print("Computations do not agree.")

    
def main():
    max_k_fast = 3

    print("-----------------------------")
    print("Results using f_fast")
    for k in range(1,max_k_fast+1):
        #  nmax for k must be >= 2*(2*k)+1 for degree <= 4k = 4
        P_even, P_odd = find_quasi_polynomials(k)
        print(f"For k={k}, P_even(m) = {P_even}")
        print(f"For k={k}, P_odd(m) = {P_odd}")


load_cached_results("results_frompy.txt")
# print(cached_results)

k =4
modulus=3
check_code(k=k,initial_n_value2=1, modulus=modulus, use_cache=True)
# main()

# for k in range(4):
#     for n in range(200):
#             if k in cached_results and n in cached_results[k]:
#                 continue
#             print(f"Working on ... n={n}, k={k}")
#             with open("results_frompy.txt", "a") as file_output:
#                 file_output.write(str(f"k= {k}, n= {n}, Result: {f_fast(n=n,k=k)}\n"))
