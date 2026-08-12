# -*- coding: utf-8 -*-
"""
H3·H5 삼중복합체 head의 비어 있는 e3_name 되살리기 (Q3 실행본, 실측 스키마 반영).

검증된 사실:
  - e3_name이 빈 head(H3=266, H5=161, + MGTbind H2/H4/OTHER)는 전부 source_db=='MGTbind'.
  - MGTbind는 e3_name이 100% 비어 있음  → 되살림은 순수 채움(덮어쓰기 없음).
  - 조인:  measurements.source_id  ==  complexes.id   (MGTbind 한정)
  - E3 위치:  target_protein=='B' → E3=protein_a,  =='A' → E3=protein_b   (생물학적으로 검증: CRBN/VHL/DDB1 = protein_a)
  - moa_type: 'heterodimerization-degradative' / '...-nondegradative' / 'homodimerization'

원칙(규칙 3·6·7):
  - 기존 컬럼 절대 안 건드림. 모든 결과는 *_recovered / e3_status / *_flag 새 컬럼.
  - 추측 금지: 못 찾으면 상태 명시(not_applicable / unknown)하고 학습 제외.
  - poi_uniprot 오염(표적 칸에 E3)은 여기서 고치지 않고 poi_swap_flag 로 표시만.
"""

import re
import pandas as pd

JOIN_DB       = "MGTbind"
TERNARY_HEADS = ["H3", "H5"]     # 삼중복합체 head (Q3 대상)
# 기존 e3_name 어휘(심볼)에 맞추기 위한 알려진 substrate-receptor 토큰
KNOWN_E3 = ["CRBN", "VHL", "DCAF15", "DCAF16", "DCAF1", "DCAF11", "KEAP1", "MDM2",
            "BIRC2", "cIAP1", "XIAP", "RNF114", "RNF126", "RNF4", "KLHDC2",
            "KLHDC3", "KBTBD4", "FBXW7", "FBW7", "BTRC", "TRIM21", "DDB1", "CUL3"]

def _e3_receptor(name):
    """'DDB1_DCAF15_DCAF15_DDA1' -> 'DCAF15' 처럼 대표 E3 심볼 추출(있으면). 없으면 원문."""
    if not name or str(name) == "nan":
        return None
    toks = [t for t in re.split(r"[_/]", str(name)) if t]
    for e in KNOWN_E3:                       # substrate-receptor 우선
        for t in toks:
            if t.upper() == e.upper():
                return e
    return str(name)                         # 못 고르면 원문 보존


def recover_e3(measurements_path, complexes_path,
               out_path="measurements_e3_recovered.tsv",
               report_path="e3_recovery_report.md"):
    m = pd.read_csv(measurements_path, sep="\t", dtype=str)
    c = pd.read_csv(complexes_path, dtype=str)

    # complexes 한 행당 (E3, 표적) 을 A/B 규칙으로 미리 계산
    def split_ab(r):
        tv = r.get("target_protein")
        t = ("" if pd.isna(tv) else str(tv)).strip().upper()
        if t == "B":   # 표적=B → E3=A
            return (r.get("protein_a_name"), r.get("protein_a_uniprot_id"),
                    r.get("protein_b_name"), r.get("protein_b_uniprot_id"), "targetB")
        if t == "A":   # 표적=A → E3=B
            return (r.get("protein_b_name"), r.get("protein_b_uniprot_id"),
                    r.get("protein_a_name"), r.get("protein_a_uniprot_id"), "targetA")
        return (None, None, None, None, "target_unknown")

    ab = c.apply(split_ab, axis=1, result_type="expand")
    ab.columns = ["_e3_name", "_e3_uni", "_poi_name", "_poi_uni", "_rule"]
    cc = pd.concat([c[["id", "moa_type"]], ab], axis=1).set_index("id")

    e3n, e3r, e3u, poin, poiu, src, status, swap = ([] for _ in range(8))
    for _, row in m.iterrows():
        is_mgt = (row.get("source_db") == JOIN_DB)
        key = row.get("source_id")
        cr = cc.loc[key] if (is_mgt and key in cc.index) else None
        moa = (cr["moa_type"] if cr is not None else "") or ""
        moa_l = moa.strip().lower()

        e3_name = e3_recep = e3_uni = poi_name = poi_uni = s = st = None
        sw = False

        if cr is not None and pd.notna(cr["_e3_name"]):
            # (a) complexes 규칙으로 되살림
            e3_name = cr["_e3_name"]
            e3_recep = _e3_receptor(cr["_e3_name"])
            e3_uni = cr["_e3_uni"]
            poi_name, poi_uni = cr["_poi_name"], cr["_poi_uni"]
            s, st = f"complexes_rule_{cr['_rule']}", "recovered"
            # 규칙 7: 기존 poi_uniprot 이 (표적 아닌) E3 쪽을 가리키면 swap 의심
            ex_poi = str(row.get("poi_uniprot") or "")
            e3set = set(str(cr["_e3_uni"]).split("_"))
            if ex_poi and ex_poi != "nan" and any(p in e3set for p in ex_poi.split("_")):
                sw = True
        elif "nondegradative" in moa_l or moa_l == "homodimerization":
            # (c) E3 해당없음: 비분해 glue / 동종이량체
            s, st = ("moa_nondegradative" if "nondeg" in moa_l else "homodimerization"), "not_applicable"
        elif is_mgt and cr is not None:
            # complex 는 있으나 target 불명 → 미상
            s, st = "target_unknown", "unknown"
        elif is_mgt:
            # MGTbind 인데 complexes 에 해당 id 없음(75 등) → PDB 폴백 대상, 지금은 미상
            s, st = ("no_complex_has_pdb" if row.get("has_experimental_pdb") == "True"
                     else "no_complex_unknown"), "unknown"
        else:
            # MGTbind 아님(MGDB/TPDdb): 이 스크립트 범위 밖 → 손대지 않음
            s, st = "not_mgtbind", None

        e3n.append(e3_name); e3r.append(e3_recep); e3u.append(e3_uni)
        poin.append(poi_name); poiu.append(poi_uni)
        src.append(s); status.append(st); swap.append(sw)

    # ── (b) 폴백: complexes 매칭 실패한 unknown 행 되살리기 ──────────────
    # 네트워크 PDB/SIFTS(체인→UniProt)는 이 세션 egress 정책상 차단됨.
    # 대신 complexes 전체에서 만든 '알려진 E3 uniprot 사전'으로 오염된 poi_uniprot 안의 E3를 회수.
    e3_uni2name = {}                       # E3 uniprot -> 대표 심볼
    for _, r in c.iterrows():
        t = ("" if pd.isna(r.get("target_protein")) else str(r["target_protein"])).strip().upper()
        uni = r["protein_a_uniprot_id"] if t == "B" else (r["protein_b_uniprot_id"] if t == "A" else None)
        nm  = r["protein_a_name"]        if t == "B" else (r["protein_b_name"]        if t == "A" else None)
        if uni and not pd.isna(uni):
            toks = str(uni).split("_"); nms = str(nm).split("_") if not pd.isna(nm) else []
            for i, u in enumerate(toks):
                if u and u != "nan":
                    e3_uni2name.setdefault(u, nms[i] if i < len(nms) else (nms[0] if nms else u))
    # 비분해 glue 앵커(E3 없음): FKBP12·14-3-3 계열
    NONDEG_ANCHOR = {"P62942", "P62869", "P31947", "P63104", "P61981",
                     "Q04917", "P27348", "P31946"}

    for i in range(len(m)):
        if status[i] != "unknown":
            continue
        poi = str(m.iloc[i]["poi_uniprot"] or "")
        toks = [t for t in poi.split("_") if t and t != "nan"]
        hit = next((t for t in toks if t in e3_uni2name), None)
        if hit:                                  # poi 칸에 알려진 E3 → 회수
            e3n[i] = e3_uni2name[hit]; e3r[i] = _e3_receptor(e3_uni2name[hit])
            e3u[i] = hit; src[i] = "pdb_fallback_e3_in_poi"; status[i] = "recovered"
        elif any(t in NONDEG_ANCHOR for t in toks):   # FKBP12/14-3-3 → E3 없음(추정)
            src[i] = "pdb_fallback_nondeg_anchor"; status[i] = "not_applicable"
        # 그 외(표적/불명)는 unknown 유지

    m["e3_name_recovered"]    = e3n     # 원문 복합체명 (예: DDB1_DCAF15_DCAF15_DDA1)
    m["e3_receptor_recovered"] = e3r    # 대표 E3 심볼 (예: DCAF15) — 기존 e3_name 어휘와 정합
    m["e3_uniprot_recovered"] = e3u
    m["poi_name_recovered"]   = poin    # 진짜 표적명 (poi_uniprot 오염 교정용, 덮어쓰진 않음)
    m["poi_uniprot_recovered"] = poiu
    m["e3_recovery_source"]   = src
    m["e3_status"]            = status  # recovered / not_applicable / unknown / (None=범위밖)
    m["poi_swap_flag"]        = swap
    m["exclude_from_ternary"] = m["e3_status"].isin(["not_applicable", "unknown"])

    # ── 리포트 ──────────────────────────────────────────────
    L = ["# E3 이름 되살림 리포트 (Q3)", ""]
    for hd in TERNARY_HEADS:
        g = m[m["head"] == hd]
        vc = g["e3_status"].value_counts(dropna=False).to_dict()
        rec = g[g["e3_status"] == "recovered"]
        L.append(f"## {hd}: {len(g)}행")
        L.append(f"- 상태별: {vc}")
        if len(rec):
            L.append(f"- 되살린 E3(대표심볼) 상위: "
                     + ", ".join(f"{k}={v}" for k, v in
                                 rec['e3_receptor_recovered'].value_counts().head(8).items()))
        L.append("")
    # 폴백 provenance 내역
    L.append("## (b) PDB 폴백 내역  (네트워크 SIFTS는 egress 차단 → 오프라인 E3사전 대체)")
    fb = m[m["e3_recovery_source"].astype(str).str.startswith("pdb_fallback")]
    L.append(f"- E3_in_poi 회수(recovered): {(fb['e3_recovery_source']=='pdb_fallback_e3_in_poi').sum()}행")
    L.append(f"- nondeg 앵커→해당없음(FKBP12·14-3-3): {(fb['e3_recovery_source']=='pdb_fallback_nondeg_anchor').sum()}행 (추정, 검토용)")
    rem = m[(m["head"].isin(TERNARY_HEADS)) & (m["e3_status"] == "unknown")]
    L.append(f"- 남은 미상: {len(rem)}행 (poi가 표적/불명 → 오프라인 회수 불가; "
             "제한 없는 환경에서 SIFTS 재시도 시 일부 회수 가능)")
    L.append("")
    # 전체 MGTbind swap 요약
    mg = m[m["source_db"] == JOIN_DB]
    L.append("## ⚠️ poi_uniprot 오염(표적 칸에 E3) — 규칙 7")
    L.append(f"- poi_swap_flag=True (MGTbind): {int(mg['poi_swap_flag'].sum()):,}행 "
             "→ 되살린 poi_uniprot_recovered 로 별도 교정 검토 필요 (여기서 덮어쓰지 않음)")
    L.append(f"- 참고: 되살림 성공 {int((mg['e3_status']=='recovered').sum()):,} / "
             f"해당없음 {int((mg['e3_status']=='not_applicable').sum()):,} / "
             f"미상 {int((mg['e3_status']=='unknown').sum()):,}")

    m.to_csv(out_path, sep="\t", index=False)
    with open(report_path, "w", encoding="utf-8") as f:
        f.write("\n".join(L))
    print(f"[done] {out_path}\n[done] {report_path}\n")
    print("\n".join(L))
    return m


if __name__ == "__main__":
    import sys
    a = sys.argv[1:]
    recover_e3(a[0], a[1],
               a[2] if len(a) > 2 else "measurements_e3_recovered.tsv",
               a[3] if len(a) > 3 else "e3_recovery_report.md")
