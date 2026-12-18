void bgbreak(){
  ROOT::EnableImplicitMT(128);
  double beamKE = 0; { std::ifstream f("settings.csv"); std::string h, v; std::getline(f, h); std::getline(f, v);
    std::stringstream hs(h), vs(v); std::string a, b; while (std::getline(hs, a, ',') && std::getline(vs, b, ',')) if (a == "BeamKE") beamKE = std::stod(b); }
  ROOT::RDataFrame df("AnglesRaw", "cuts/cut_angles_all.root");
  const std::string base = Form("zdcKEAllD > %.6f && thetaRelND * 57.29578 >= 0 && thetaRelND * 57.29578 <= 1", 0.9 * beamKE);
  auto cl = df.Filter(base + " && nSharedPlanes == 0 && nPlanesUsed >= 3");
  auto mg = df.Filter(base + " && nPlanesHitEv > 0 && nTrackerHitsEv == nPlanesHitEv && nRecoEv == 1 && nPlanesUsed >= 3");
  auto bgc = cl.Filter("evClass != 0");
  auto h1 = bgc.Histo1D({"a", "", 8, -0.5, 7.5}, "nRecoEv");
  auto h2 = bgc.Histo1D({"b", "", 3, -0.5, 2.5}, "evClass");
  auto h3 = bgc.Histo1D({"c", "", 14, -0.5, 13.5}, "nPlanesUsed");
  auto nCl = cl.Filter("evClass == 0").Count(), nClB = bgc.Count();
  auto nMgB = mg.Filter("evClass != 0").Count();
  auto bgOnlyClean = bgc.Filter("!(nPlanesHitEv > 0 && nTrackerHitsEv == nPlanesHitEv)").Count(); // fail the event avg-1-hit rule
  auto bgMultiTrack = bgc.Filter("nRecoEv != 1").Count();
  auto bgSingle = bgc.Filter("nRecoEv == 1").Count();
  auto bgSingleAvg = bgc.Filter("nRecoEv == 1 && !(nPlanesHitEv > 0 && nTrackerHitsEv == nPlanesHitEv)").Count();
  printf("RES clean: CE %llu nonCE %llu | megacut nonCE %llu\n", *nCl, *nClB, *nMgB);
  printf("RES clean nonCE: in events with nRecoEv != 1: %llu, nRecoEv == 1: %llu (of those failing avg-1-hit: %llu); failing avg-1-hit overall: %llu\n", *bgMultiTrack, *bgSingle, *bgSingleAvg, *bgOnlyClean);
  for (int i = 1; i <= h1->GetNbinsX(); i++) if (h1->GetBinContent(i) > 0) printf("RES nRecoEv=%d: %.0f\n", i - 1, h1->GetBinContent(i));
  for (int i = 1; i <= 3; i++) printf("RES evClass=%d: %.0f\n", i - 1, h2->GetBinContent(i));
  for (int i = 1; i <= h3->GetNbinsX(); i++) if (h3->GetBinContent(i) > 0) printf("RES nPlanesUsed=%d: %.0f\n", i - 1, h3->GetBinContent(i));
}
