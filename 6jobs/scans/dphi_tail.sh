#!/bin/zsh
# Tail check of dPhiDeg in cuts/misalign_tracks.root (run inside build/root/<run>/): fractions of theta < 1 deg rows with a large |dPhi|, per seed too.
cat > dphi_tail.C <<'EOF'
void dphi_tail(){
    ROOT::EnableImplicitMT();
    ROOT::RDataFrame df("Misalign", "cuts/misalign_tracks.root");
    auto lo = df.Filter("thetaDeg < 1");
    auto n = lo.Count();
    auto h = lo.Histo1D({"h", "", 360, -180, 180}, "dPhiDeg");
    auto n10 = lo.Filter("abs(dPhiDeg) > 10").Count();
    auto n45 = lo.Filter("abs(dPhiDeg) > 45").Count();
    auto n90 = lo.Filter("abs(dPhiDeg) > 90").Count();
    auto sMed = lo.Filter("abs(dPhiDeg) < 10").Define("d2", "double(dPhiDeg) * dPhiDeg").Sum<double>("d2");
    auto nIn = lo.Filter("abs(dPhiDeg) < 10").Count();
    auto hs = lo.Filter("abs(dPhiDeg) > 45").Histo1D({"hs", "", 20, 0.5, 20.5}, "seed");
    printf("theta<1 rows %llu\n", *n);
    printf("frac |dPhi|>10 %.5f, >45 %.5f, >90 %.5f\n", (double)*n10 / *n, (double)*n45 / *n, (double)*n90 / *n);
    printf("rms dPhi of |dPhi|<10 core %.3f deg\n", std::sqrt(*sMed / *nIn));
    printf("full rms %.3f deg\n", h->GetRMS());
    printf("per seed count |dPhi|>45:");
    for (int i = 1; i <= 20; i++) printf(" %d", (int)hs->GetBinContent(i));
    printf("\n");
}
EOF
root -l -b -q dphi_tail.C
