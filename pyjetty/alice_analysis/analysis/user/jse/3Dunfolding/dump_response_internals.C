// dump_response_internals.C  — run with your usual RooUnfold-enabled root:
// nominal (defaults):
//   root -l -b -q dump_response_internals.C
// systematic variation, e.g. trkeff_s1:
//   root -l -b -q 'dump_response_internals.C("/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/jse/rms_syst/trkeff_s1/62451396/response_groomed_forunfolding_merged.root", "/global/cfs/cdirs/alice/blianggi/mypyjetty/storage/jse/rootfiles/sys/unfolding/trkeff_s1/response_internals_trkeff_s1.root")'
void dump_response_internals(
    const TString& rm_file = "/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/jse/rms/60403841/response_groomed_forunfolding_merged.root",
    const TString& outfile = "/global/cfs/cdirs/alice/blianggi/mypyjetty/storage/jse/rootfiles/unfolding/response_internals.root") {
    auto f = TFile::Open(rm_file);
    auto out = TFile::Open(outfile, "RECREATE");
    for (auto* lab : {"AA", "AB", "BB", "rad"}) {
        auto* resp = (RooUnfoldResponse*) f->Get(TString::Format("groomed_%s_roounfold_response", lab));
        out->WriteObject(resp->Htruth(),    TString::Format("Htruth_%s", lab));
        out->WriteObject(resp->Hmeasured(), TString::Format("Hmeasured_%s", lab));
    }
    out->Close();
}
