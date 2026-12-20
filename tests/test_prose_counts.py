"""Every number quoted in the prose is computed from results/ and must appear in the sentence that quotes it; the
off-by-one variants must not. Also: banned wording, personal paths, paths named in prose, bibliography keys, metadata."""
import glob, json, math, os, re, shutil, subprocess, sys, tempfile
import pytest
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "checks"))
import s3s3_counts as C

def seed_numbers():
    d = C.L("s3s3_pencil_seed.json")
    plan = [(a, b, c) for a in range(0, 13, 2) for b in range(0, a + 1, 2) for c in range(0, b + 1, 2) if a + b + c <= 24]
    over = [t for t in plan if math.prod(x + 1 for x in t) > 400]; within = [t for t in plan if t not in over]
    rec = len(d["sectors"]); s = C.summary("seed")
    return dict(plan=len(plan), over=len(over), within=len(within), rec=rec, comp=s["computed"], nof=s["no_forms"], pairs=s["pairs"],
                unreached=len(within) - rec, uncovered=len(plan) - rec, nonzero=s["nonzero"])

def expected(root):
    i, g, sd = C.summary("int"), C.summary("gamma"), seed_numbers()
    gp, tp = C.gamma_detail(); rt = C.L("s3s3_reptheory.json"); tab = rt["sectors_sorted_a_ge_b_ge_c"]
    from collections import Counter; gc = Counter(x[4] for x in gp)
    ints = sorted((x[0], round(x[1])) for x in gp if abs(x[1] - round(x[1])) < 1e-9)
    assert ints == [("(4, 4, 0)", 5), ("(8, 4, 0)", 9)]
    n2 = C.summary("int")["max_N2"]; n2 = max(n2, g["max_N2"], C.summary("seed")["max_N2"])
    up = math.ceil(n2 / 10 ** math.floor(math.log10(n2)) * 10) / 10
    nid = len(C.L("s3s3_exact_lemmaR.json")["identities"]); nctrl = sum(v["control_fails"] is True for v in C.L("s3s3_exact_lemmaR.json")["identities"].values())
    D07, D08, D05, D02, RM = "docs/07_numerical_checks.md", "docs/08_status.md", "docs/05_rate1_first_mode_and_nonresonance.md", "docs/02_identities_spectrum_and_representation_theory.md", "README.md"
    return [
        (D07, "{} sector entries, of which {} carry forms and {} have no equivariant forms; {} sector–rate pairs", i["entries"], i["computed"], i["no_forms"], i["pairs"]),
        (D07, "{} sectors, of which {} carry forms and {} have no equivariant forms; {} sector–rate pairs", g["entries"], g["computed"], g["no_forms"], g["pairs"]),
        (D07, "At the γ-root: {} pairs. In the {} with g > 0, excess = jump = g ({} with g = 1, {} with g = 2, {} with g = 3", len(gp), sum(1 for x in gp if x[4]), gc[1], gc[2], gc[3]),
        (D07, "In the {} with g = 0, excess 0. Of these {} γ-roots, two are integers", gc[0], len(gp)),
        (D07, "the other {} are non-integer", len(gp) - 2),
        (D07, "T-singular rate c = 4(λ+1)(λ+3): {} pairs", len(tp)),
        (D07, "The seed set (doc 06) has {} sorted sectors; {} have dim > 400 and are not computed", sd["plan"], sd["over"]),
        (D07, "{} are within the bound", sd["within"]),
        (D07, "Computed: all {} sectors within the bound** ({} carry forms and were computed, {} have no equivariant forms), {} sector–rate pairs", sd["rec"], sd["comp"], sd["nof"], sd["pairs"]),
        (D07, "Not computed in this release [O]:** the {} sectors with dim > 400", sd["over"]),
        (D08, "18 records hold, {} controls fail", nctrl),
        (D08, "Integer rates k = 1..6, {} sector entries", i["entries"]),
        (D08, "γ-root and T-singular rates, {} sectors", g["entries"]),
        (D08, "Seed levels j = 1..6 in all {} sectors of the seed set within the size bound ({} computed, {} with no equivariant forms)", sd["rec"], sd["comp"], sd["nof"]),
        (D08, "Seed levels in the {} sectors of the seed set with dim > 400", sd["over"]),
        ("CHANGELOG.md", "the seed-level run covers all {} sectors within the size bound ({} computed, {} with no equivariant forms, {} sector–rate pairs); the {} sectors with dim > 400", sd["rec"], sd["comp"], sd["nof"], sd["pairs"], sd["over"]),
        (RM, "in all {} sectors within the size bound that the S₃-orbit seed reaches by level 6 ({} carry forms; {} sector–rate pairs)", sd["rec"], sd["comp"], sd["pairs"]),
        (RM, "the {} sectors with dim > 400 are not computed", sd["over"]),
        (RM, "Seed-level numerics in the {} sectors with dim > 400", sd["over"]),
        (D08, "[C] {} pairs, doc 07 §2", len(tp)),
        ("docs/03_theorem_R_genuine_indicial_roots.md", "the {} identity records E0–E6", nid),
        ("docs/10_limitations_and_open_problems.md", "cover all {} sectors of the seed set within the size bound (doc 07 §3); the other {} sectors", sd["rec"], sd["uncovered"]),
        ("docs/09_audit.md", "the final stored file records all {} sectors within the size bound", sd["rec"]),
        ("docs/09_audit.md", "Every one of the {} identity records", nid),
        (D02, "In the {} sorted sectors", len(tab)),
        (D02, "is positive in {} of them", sum(1 for v in tab.values() if v["g"])),
        (D02, "It is defined in {} sectors", sum(1 for v in tab.values() if v["g"] is not None)),
        (D02, "nor in the {} sectors with n₀ = n₁ = n₂ = 0 (all {} sectors with a + b + c₃ odd and {} with a + b + c₃ even)",
         sum(1 for v in tab.values() if not any(v["homs"][:3])),
         sum(1 for k in tab if sum(map(int, k.strip("()").split(","))) % 2),
         sum(1 for k, v in tab.items() if not any(v["homs"][:3]) and sum(map(int, k.strip("()").split(","))) % 2 == 0)),
        (D05, "the integer genuine roots with g > 0 and k ≤ 60 number {}", len(rt["integer_resonances_with_g_pos_k_le_60"])),
        (RM, "Integer rates k = 1..6 in {} sector entries ({} carry forms)", i["entries"], i["computed"]),
        (RM, "in {} sectors ({} carry forms): {} γ-root pairs and {} T-singular pairs", g["entries"], g["computed"], len(gp), len(tp)),
    ], up

def text(root, p): return open(os.path.join(root, p), encoding="utf-8").read()

def check_counts(root):
    items, up = expected(root)
    for path, tmpl, *vals in items:
        t = text(root, path)
        assert tmpl.format(*vals) in t, (path, tmpl.format(*vals))
        for k, v in enumerate(vals):
            if isinstance(v, int):
                for dv in (-1, 1):
                    w = list(vals); w[k] = v + dv
                    assert tmpl.format(*w) not in t, (path, tmpl.format(*w))
    # the seed run is complete within the bound, and the non-zero excess cases are exactly the ones the prose names
    sd = seed_numbers(); D07 = "docs/07_numerical_checks.md"
    assert sd["rec"] == sd["within"] and sd["unreached"] == 0
    assert sd["nonzero"] == [("(2, 2, 0)", "1.424429", 1, 1)] and C.summary("int")["nonzero"] == [("(4, 4, 0)", "5.000000", 1, 1)]
    assert "The only non-zero excess is (2,2,0) at j = 1 (the seed itself): excess 1, jump 1." in text(root, D07)
    assert "The only non-zero excess is (4,4,0) at k = 5: excess 1, jump 1 (= g)." in text(root, D07)
    t = text(root, "docs/07_numerical_checks.md")
    assert f"is ≤ {up:.1f}e-13" in t and up * 1e-13 >= max(C.summary(m)["max_N2"] for m in ("int", "gamma", "seed"))

def test_prose_counts(): check_counts(ROOT)

def test_mutation_is_caught():
    d = tempfile.mkdtemp(); 
    try:
        for sub in ("docs",): shutil.copytree(os.path.join(ROOT, sub), os.path.join(d, sub))
        shutil.copy(os.path.join(ROOT, "README.md"), d)
        shutil.copy(os.path.join(ROOT, "CHANGELOG.md"), d)
        p = os.path.join(d, "docs/07_numerical_checks.md"); t = open(p, encoding="utf-8").read()
        for old, new in (("93 sector entries", "94 sector entries"), ("41 pairs, all with excess 0", "40 pairs, all with excess 0"), ("≤ 6.0e-13", "≤ 5.9e-13")):
            assert old in t
            open(p, "w", encoding="utf-8").write(t.replace(old, new))
            with pytest.raises(AssertionError): check_counts(d)
        open(p, "w", encoding="utf-8").write(t)
        for f, old, new in (("CHANGELOG.md", "(43 computed,", "(42 computed,"), ("README.md", "258 sector–rate pairs", "257 sector–rate pairs")):
            q = os.path.join(d, f); u = open(q, encoding="utf-8").read(); assert old in u
            open(q, "w", encoding="utf-8").write(u.replace(old, new))
            with pytest.raises(AssertionError): check_counts(d)
            open(q, "w", encoding="utf-8").write(u)
        check_counts(d)
    finally: shutil.rmtree(d, ignore_errors=True)

def all_files():
    out = []
    for dp, dn, fn in os.walk(ROOT):
        dn[:] = [x for x in dn if x not in (".git", ".venv", "__pycache__", ".pytest_cache", "work")]
        out += [os.path.join(dp, f) for f in fn if not f.endswith(".pyc")]
    return out

def prose_files():
    out = ["README.md", "CHANGELOG.md", "CITATION.cff", "RELEASE_CHECKLIST.md", ".zenodo.json", "vendor/README.md"]
    return out + sorted(glob.glob("docs/*.md", root_dir=ROOT)) + sorted(glob.glob("notes/*.md", root_dir=ROOT))

def banned():
    d, z, t, tr = "du" + "al", "ze" + "ro", "ti" + "me", "tra" + "vel"
    words = [d + " " + z, d + "-" + z, d + z, d + "_" + z, t + " " + tr, t + "-" + tr, t + tr, t + "_" + tr,
             "L" + "LM", "lang" + "uage model", "artif" + "icial intelligence", "chat" + "bot"]
    return words, re.compile(r"\b" + "A" + "I" + r"\b")

def test_no_banned_words_anywhere():
    words, short_re = banned()
    for f in all_files():
        t = open(f, encoding="utf-8", errors="ignore").read()
        low = t.lower()
        for w in words: assert w.lower() not in low, (f, w)
        assert not short_re.search(t), f

def test_no_personal_paths():
    bad = ["/" + "work" + "space", "/" + "home/", "C:" + "\\", "E:" + "\\", "Cava" + "naugh"]
    for f in all_files():
        t = open(f, encoding="utf-8", errors="ignore").read()
        for b in bad: assert b not in t, (f, b)
    for p in prose_files(): assert "/" + "tmp" not in text(ROOT, p), p

def test_paths_named_in_prose_exist():
    for p in prose_files():
        for tok in re.findall(r"`([^`\s]+)`", text(ROOT, p)):
            tok = tok.split("::")[0]
            if "/" not in tok or tok.startswith("http") or "*" in tok: continue
            assert os.path.exists(os.path.join(ROOT, tok)), (p, tok)

def test_bibliography_keys():
    keys = set(re.findall(r"@\w+\{(\w+),", text(ROOT, "references.bib")))
    cited = set()
    for p in prose_files(): cited |= set(re.findall(r"\[([A-Z][A-Za-z0-9]*?(?:\d{4}|Release))\b", text(ROOT, p)))
    assert cited <= keys, cited - keys
    assert keys <= cited, keys - cited

def test_citation_abstract_equals_zenodo_description():
    cff = text(ROOT, "CITATION.cff"); z = json.loads(text(ROOT, ".zenodo.json"))
    ab = cff.split("abstract: >-\n", 1)[1]; body = []
    for line in ab.split("\n"):
        if line and not line.startswith("  "): break
        body.append(line[2:])
    c = dict(abstract="\n".join(body), title=re.search(r'^title: "(.*)"$', cff, re.M).group(1), version=re.search(r'^version: "(.*)"$', cff, re.M).group(1))
    desc = z["description"].replace("</p><p>", "\n\n").replace("<p>", "").replace("</p>", "")
    norm = lambda s: re.sub(r"[ \t]+", " ", re.sub(r"(?<!\n)\n(?!\n)", " ", s)).strip()
    assert norm(c["abstract"]) == norm(desc)
    assert c["title"] == z["title"] and z["version"] == c["version"] == "1.3.0"
    assert z["creators"] == [{"name": "Dykes, Shawn Lee"}] and z["license"] == "cc-by-4.0"
    rel = {(r["relation"], r["identifier"]) for r in z["related_identifiers"]}
    assert ("isSupplementTo", "10.5281/zenodo.25094187") in rel and ("isSupplementTo", "10.5281/zenodo.25108131") in rel
    assert "24868109" not in json.dumps(z) + text(ROOT, "CITATION.cff")

def test_quoted_test_count():
    r = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q"], cwd=ROOT, capture_output=True, text=True)
    n = int(re.search(r"(\d+) tests? collected", r.stdout).group(1))
    assert f"full test suite ({n} tests)" in text(ROOT, "README.md")
    assert f"{n} passed" in text(ROOT, "RELEASE_CHECKLIST.md")
