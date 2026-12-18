void chk_hits(const char* run){
  ROOT::EnableImplicitMT(32);
  ROOT::RDataFrame df("AnglesRaw", std::string("../build/root/")+run+"/cuts/cut_angles_all.root", {"evClass","nPlanesUsed","nHits"});
  for (int cls=0; cls<2; cls++){
    auto d = df.Filter(cls==0 ? "evClass<=1" : "evClass==2");
    auto n=d.Count(), mp=d.Mean("nPlanesUsed"), mh=d.Mean("nHits"), mx=d.Max("nPlanesUsed");
    auto f=d.Filter("nPlanesUsed>=nHits-0 && nPlanesUsed>=0").Count();
    printf("%s %s tracks=%llu meanPlanesUsed=%.3f meanHits=%.3f maxPlanes=%.0f\n", run, cls==0?"signal":"bkg", (ULong64_t)*n, *mp, *mh, *mx);
  }
}
