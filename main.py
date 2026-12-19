import gc
gc.disable()

try:
    import posix as _io
    _IN_DIR = _io.environ.get(b"MAKEFUN_INPUT_DIR", b"/input").decode()
    _OUT_DIR = _io.environ.get(b"MAKEFUN_OUTPUT_DIR", b"/output").decode()
except ImportError:
    import nt as _io
    _IN_DIR = _io.environ.get("MAKEFUN_INPUT_DIR", "/input")
    _OUT_DIR = _io.environ.get("MAKEFUN_OUTPUT_DIR", "/output")

_O_BIN = getattr(_io, "O_BINARY", 0)
_UNIT = [1]
_GUARD = [8192]
_MASK = [16383]
_STEP = [14]


def _grow_swar(limit):
    while len(_UNIT) <= limit:
        st = _STEP[-1]
        u = _UNIT[-1] | (_UNIT[-1] << st)
        _UNIT.append(u)
        _GUARD.append(u << 13)
        st <<= 1
        _STEP.append(st)
        _MASK.append((1 << st) - 1)


def _lane_weights(row, seq, width, anchor, unit, step):
    a0 = row[seq[0]]
    if width == 1:
        return a0 << 14, row[anchor] + a0
    a1 = row[seq[1]]
    vec = (a0 << 14) | (a1 << 28) | ((a0 + a1) << 42)
    tot = row[anchor] + a0 + a1
    for idx in range(2, width):
        wt = row[seq[idx]]
        sh = step[idx]
        if wt:
            vec |= (vec + wt * unit[idx]) << sh
            tot += wt
        else:
            vec |= vec << sh
    return vec, tot


def _swar_pair_or_indep(mat, seq, k, indep_cnt):
    anchor = seq[k - 1]
    use_pair = indep_cnt <= 1 and k >= 4
    width = k - 3 if use_pair else k - 1 - indep_cnt
    if width <= 0:
        r_anc = mat[anchor]
        return sum(r_anc[seq[i]] for i in range(k - 1))
    unit = _UNIT
    if len(unit) <= width:
        _grow_swar(width)
    guard = _GUARD
    mask_t = _MASK
    step = _STEP

    p0 = seq[0]
    w0a = mat[p0][anchor]
    if width == 1:
        state = w0a << 14
    else:
        p1 = seq[1]
        w01 = mat[p0][p1]
        w1a = mat[p1][anchor]
        state = ((w0a + w01) << 14) | ((w1a + w01) << 28) | ((w0a + w1a) << 42)
        for d in range(2, width):
            wv, deg_d = _lane_weights(mat[seq[d]], seq, d, anchor, unit, step)
            state = (state + wv) | ((state + (deg_d * unit[d] - wv)) << step[d])

    um = unit[width]
    gm = guard[width]
    if use_pair:
        u, v = seq[width], seq[width + 1]
        wu, du = _lane_weights(mat[u], seq, width, anchor, unit, step)
        wv, dv = _lane_weights(mat[v], seq, width, anchor, unit, step)
        e_uv = mat[u][v]
        d_both = du + dv
        g_same0 = wu + wv
        g_same1 = d_both * um - g_same0
        df = (g_same0 | gm) - g_same1
        sg = df & gm
        best_same = g_same1 + (df & (sg - (sg >> 13)))
        bv = dv * um - wv
        if e_uv:
            g_diff0 = wu + bv + e_uv * um
            g_diff1 = (d_both + (e_uv << 1)) * um - g_diff0
        else:
            g_diff0 = wu + bv
            g_diff1 = d_both * um - g_diff0
        df2 = (g_diff0 | gm) - g_diff1
        sg2 = df2 & gm
        best_diff = g_diff1 + (df2 & (sg2 - (sg2 >> 13)))
        df3 = (best_same | gm) - best_diff
        sg3 = df3 & gm
        state += best_diff + (df3 & (sg3 - (sg3 >> 13)))
    else:
        for pos in range(width, k - 1):
            wu, du = _lane_weights(mat[seq[pos]], seq, width, anchor, unit, step)
            opp = du * um - wu
            df = (wu | gm) - opp
            sg = df & gm
            state += opp + (df & (sg - (sg >> 13)))

    for d in range(width - 1, -1, -1):
        hi = state >> step[d]
        lo = state & mask_t[d]
        gd = guard[d]
        df = (hi | gd) - lo
        sg = df & gd
        state = lo + (df & (sg - (sg >> 13)))
    return state


def _eval_core(mat, nbr_bits, nodes, mask_all, edge_cnt):
    k = len(nodes)
    if k == 3:
        x, y, z = nodes
        w1, w2, w3 = mat[x][y], mat[x][z], mat[y][z]
        return w1 + w2 + w3 - min(w1, w2, w3)
    if k <= 6 or edge_cnt >= ((k * (k - 1)) >> 1) - 1:
        return _swar_pair_or_indep(mat, nodes, k, 1)

    pool = mask_all
    indep = 0
    while pool:
        rem = pool
        pick = -1
        low_deg = 99
        while rem:
            lb = rem & -rem
            v = lb.bit_length() - 1
            rem ^= lb
            deg = (nbr_bits[v] & pool).bit_count()
            if deg < low_deg:
                low_deg = deg
                pick = v
                if deg == 0:
                    break
        b_pick = 1 << pick
        indep |= b_pick
        pool &= ~(b_pick | nbr_bits[pick])

    cnt = indep.bit_count()
    if cnt <= 1:
        return _swar_pair_or_indep(mat, nodes, k, 1)
    free_list = [v for v in nodes if indep & (1 << v)]
    core_list = [v for v in nodes if not (indep & (1 << v))]
    return _swar_pair_or_indep(mat, core_list[:-1] + free_list + [core_list[-1]], k, cnt)


def _solve_one(nv, ne, nums, cur):
    if ne == 1:
        return nums[cur + 2], cur + 3
    if ne == 2:
        return nums[cur + 2] + nums[cur + 5], cur + 6
    stop = cur + 3 * ne
    ws = nums[cur + 2 : stop : 3]
    if ne == ((nv * (nv - 1)) >> 1):
        w_first = ws[0]
        if ws.count(w_first) == ne:
            return w_first * (nv >> 1) * ((nv + 1) >> 1), stop
        if nv == 3:
            return sum(ws) - min(ws), stop
        mat = [[0] * nv for _ in range(nv)]
        for u, v, w in zip(nums[cur:stop:3], nums[cur + 1 : stop : 3], ws):
            mat[u][v] = mat[v][u] = w
        return _swar_pair_or_indep(mat, list(range(nv)), nv, 1), stop

    mat = [[0] * nv for _ in range(nv)]
    nbr_bits = [0] * nv
    for u, v, w in zip(nums[cur:stop:3], nums[cur + 1 : stop : 3], ws):
        mat[u][v] = mat[v][u] = w
        nbr_bits[u] |= 1 << v
        nbr_bits[v] |= 1 << u

    total_cut = 0
    leaves = 0
    for u in range(nv):
        nb = nbr_bits[u]
        if nb and not (nb & (nb - 1)):
            leaves |= 1 << u
    while leaves:
        lb = leaves & -leaves
        leaves ^= lb
        u = lb.bit_length() - 1
        nb = nbr_bits[u]
        if not nb:
            continue
        v = nb.bit_length() - 1
        total_cut += mat[u][v]
        nbr_bits[u] = 0
        nv_mask = nbr_bits[v] ^ lb
        nbr_bits[v] = nv_mask
        if nv_mask and not (nv_mask & (nv_mask - 1)):
            leaves |= 1 << v

    full_mask = (1 << nv) - 1
    if total_cut == 0 and ne > ((nv * nv) >> 2):
        half_nv = nv >> 1
        if all(m_u.bit_count() >= half_nv for m_u in nbr_bits):
            return _eval_core(mat, nbr_bits, list(range(nv)), full_mask, ne), stop

    seen = 0
    for root in range(nv):
        rb = 1 << root
        if (seen & rb) or not nbr_bits[root]:
            continue
        sides = [rb, 0]
        wave = rb
        turn = 0
        is_bip = True
        while wave:
            acc = 0
            wf = wave
            while wf:
                lb = wf & -wf
                acc |= nbr_bits[lb.bit_length() - 1]
                wf ^= lb
            if acc & sides[turn]:
                is_bip = False
            wave = acc & ~(sides[0] | sides[1])
            turn ^= 1
            sides[turn] |= wave

        comp = sides[0] | sides[1]
        seen |= comp
        nodes = []
        scan = comp
        w_sum = 0
        w_min = 101
        e_cnt = 0
        while scan:
            lb = scan & -scan
            u = lb.bit_length() - 1
            nodes.append(u)
            scan ^= lb
            ru = mat[u]
            rem_nb = nbr_bits[u] & scan
            while rem_nb:
                nb_lb = rem_nb & -rem_nb
                ew = ru[nb_lb.bit_length() - 1]
                w_sum += ew
                if ew < w_min:
                    w_min = ew
                e_cnt += 1
                rem_nb ^= nb_lb
        if is_bip:
            total_cut += w_sum
        elif e_cnt == len(nodes):
            total_cut += w_sum - w_min
        else:
            total_cut += _eval_core(mat, nbr_bits, nodes, comp, e_cnt)
    return total_cut, stop


def _run():
    for fname in _io.listdir(_IN_DIR):
        if fname.endswith(".in"):
            fd_in = _io.open(_IN_DIR + "/" + fname, _io.O_RDONLY | _O_BIN)
            raw = _io.read(fd_in, _io.fstat(fd_in).st_size or (1 << 20))
            _io.close(fd_in)
            nums = [int(tok) for tok in raw.split()]
            t_cnt = nums[0]
            idx = 1
            ans_lines = []
            for _ in range(t_cnt):
                val, idx = _solve_one(nums[idx], nums[idx + 1], nums, idx + 2)
                ans_lines.append(str(val))
            payload = ("\n".join(ans_lines) + "\n").encode()
            fd_out = _io.open(
                _OUT_DIR + "/" + fname[:-2] + "out",
                _io.O_WRONLY | _io.O_CREAT | _io.O_TRUNC | _O_BIN,
                0o666,
            )
            _io.write(fd_out, payload)
            _io.close(fd_out)
            _io._exit(0)


_run()
