"""The descriptive screen fixed in PLAN.md. No automatic opening of new data."""
from base import *
def evaluate(out,awake=False):
    t=Tables(out)
    rows=t("windows");people=t("people")
    s=read(out/"summary.json")
    means=s["equal_person_mean"]
    who=list(dict.fromkeys(r["person"] for r in rows))
    check(len(who)==(12 if awake else 2),"effective count")
    rng=np.random.default_rng(233147)
    draws=[]
    for r in rows:
        shifts=[float(v["beta"]) for v in t("shifts",run_id=r["run_id"]) if v["name"].startswith("roll")]
        draws.append(rng.choice(np.asarray(shifts[6:-5]),size=50000))
    a=np.mean([np.mean([q for q,r in zip(draws,rows) if r["person"]==p],axis=0)
                for p in sorted(who)],axis=0)
    np.testing.assert_allclose(a.std(),s["shifts"]["sd"],atol=1.e-10)
    threshold=float(np.quantile(abs(a),.95))
    signs={int(np.sign(float(r["front"]))) for r in people}
    valid=all(float(r["invalid_fraction"])<=.01 for r in t("quality"))
    recovery=all(.48<=float(r["added"])<=.72 and -.72<=float(r["negative_added"])<=-.48 for r in rows)
    tests=dict(valid_increments=valid,paired_recovery=recovery,
               agreement=len(signs)==1 and 0 not in signs,
               exceeds_absolute_shift_threshold=abs(means["front"])>threshold,
               exceeds_abs_cycle=abs(means["front"])>abs(means["cycle"]),
               improves_held_blocks=means["F_cv_ppm"]>0,
               beats_cycle_held=means["F_cv_ppm"]>means["cycle_F_cv_ppm"],
               improves_from_other_in_each=all(float(r["F_other_ppm"])>0 for r in people))
    return dict(criteria=tests,shift_abs_95=threshold,passed=all(tests.values()),
        setting="awake background only" if awake else "exploratory sleep comparison",
        interpretation="Descriptive screen only. No expansion, population test or inference of mechanism.")

def verify_rechecks(folder):
    t=Tables(folder)
    rows=t("raw_recheck")
    check(len(rows)==len(t("windows")),"independent calculation")
    for r in rows:
        for k in ("F","Z"):
            expected=t.one("effects",level="adjusted",model=k,partial="D",run_id=r["run_id"])
            check(abs(float(expected["beta"])-float(r[k]))<1.e-6 and float(r[k+"_abs_error"])<1.e-6,"independent slope")

if __name__=="__main__":
    folder=Path(sys.argv[1])
    verify_rechecks(folder)
    save(folder/"decision.json",evaluate(folder,"--awake" in sys.argv))
