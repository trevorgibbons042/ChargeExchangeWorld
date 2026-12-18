#pragma once
// The two phi fits that use the phi error of every track, as pages of pdfs: Chi2CellPages (chi2 fit in phi x theta cells with the horizontal bar of every theta slice, the pages of chi2_2d.pdf) and
// AvgCosPages (unbinned fit with the cosine averaged over the phi error of every track, the pages of avgcos_fit.pdf). PErrorBudget.cpp (total recon of 8_megaCutTube, plots/11_errorBudget) and
// F9_PlotReconNew.cpp (the CE and the total recon sample of every folder, plots/.../2_phi_cosfit) call them on their own track lists, so there is one implementation.
// No globals with a runtime initializer in this header (the LCRC ACLiC rule of CLAUDE.md).
#include "FitCore.h"
#include <TPaveText.h>
#include <TGraph.h>
#include <TLegend.h>
#include <algorithm>
#include <cmath>
#include <fstream>

// One recon track. ph, thDeg: block phi and theta in the est neutron frame (degrees), a: A_eff of the track, h1: est neutron phi range half width (rad), b: |block phi - true position fit phi| (rad, 0 where the true position fit is not known),
// dTrue: est n frame phi - true n frame phi in degrees (sim truth of the CE neutron, hasTrue only for the CE recon tracks)
struct PhiTrackIn {double ph, thDeg, a, h1, b, dTrue; bool hasTrue;};
struct PhiPagesOut {double p = 0, err = 0, chi2 = 0, pull = 0, syst = 0; int ndf = 0;};

namespace phierr {
inline std::vector<std::string> Wrap(std::string t, size_t w){ // the cuts text split at ", " into lines of at most w characters
    while (t.rfind(", ", 0) == 0) t = t.substr(2);
    std::vector<std::string> v; std::string cur;
    size_t pos = 0;
    while (pos < t.size()){
        size_t nx = t.find(", ", pos); const std::string part = t.substr(pos, nx == std::string::npos ? std::string::npos : nx - pos + 1);
        if (!cur.empty() && cur.size() + part.size() + 1 > w){v.push_back(cur); cur.clear();}
        cur += (cur.empty() ? "" : " ") + part; pos = nx == std::string::npos ? t.size() : nx + 2;
    }
    if (!cur.empty()) v.push_back(cur);
    return v;
}
inline void Header(TCanvas& c, TLatex& t, const std::vector<std::string>& lines){ // the header lines from the top down, the top margin grows with the number of lines (3 lines 0.17)
    c.SetTopMargin(0.065 + 0.035 * lines.size());
    for (size_t i = 0; i < lines.size(); i++) t.DrawLatex(0.13, 0.955 - 0.035 * i, lines[i].c_str());
}
inline void WriteCsv(const std::string& pdf, const std::string& rows){ // quantity,value,error of the plot, next to the pdf (<pdf name>.csv, overwritten on every run)
    std::string f = pdf; if (f.size() > 4 && f.compare(f.size() - 4, 4, ".pdf") == 0) f.resize(f.size() - 4);
    std::ofstream o(f + ".csv"); o.precision(8); o << "quantity,value,error\n" << rows;
}
inline std::string Row(const std::string& q, double v, double e = NAN){return q + "," + std::to_string(v) + "," + (std::isfinite(e) ? std::to_string(e) : std::string()) + "\n";}
inline double Width68(std::vector<double> v){if (v.empty()) return 0.0; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, (size_t)(0.68 * v.size()))];}
}

// The chi2 fit: 36 phi bins, one N_0 and A_avg, the horizontal bar of every bin (the 68% width of |est n phi - true n phi| of the CE recon tracks of the bin). cutText: the sample and cuts of the header, A: A_avg of the sample and errA its error, pTrue: the true P (the line of the plot), syst: the systematic error of P (NAN: none, the pages show the statistical error only)
// pdf: written as a 2 page pdf (the fit page and chi2 against P). Returns P, its error (the chi2 + 1 interval), chi2 and ndf.
inline PhiPagesOut Chi2CellPages(const std::vector<PhiTrackIn>& trk, const std::string& pdf, const std::string& cutText, double A, double errA, double pTrue, double syst){
    const double rad = 180.0 / TMath::Pi();
    const int nF = 36; // 36 phi bins of 10 degree: N(phi) = N_0 (1 + P A_avg cos phi), one N_0 (profiled out) and the A_avg of the sample, no theta bins
    const double dPh = (kBlockPhiHi - kBlockPhiLo) / nF;
    std::vector<double> cnt(nF, 0.0), sx(nF, 0.0), dAll;
    std::vector<std::vector<double>> dBin(nF);
    for (const PhiTrackIn& q : trk){
        const int jf = (int)std::floor((q.ph - kBlockPhiLo) / dPh);
        if (jf < 0 || jf >= nF) continue;
        cnt[jf]++;
        if (q.hasTrue){
            double d = std::fmod(q.dTrue, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360;
            dBin[jf].push_back(std::fabs(d)); dAll.push_back(std::fabs(d));
        }
    }
    // the error of a bin is N + (f' sigma_x)^2, f' = -N_0 P A_avg sin phi the slope of the fit, sigma_x the horizontal bar of that bin: the 68% width of |est n frame phi - true n frame phi| of the CE recon tracks in the bin (the whole sample's where fewer than 3)
    const double wAll = phierr::Width68(dAll);
    for (int jf = 0; jf < nF; jf++) sx[jf] = (dBin[jf].size() >= 3 ? phierr::Width68(dBin[jf]) : wAll) / rad;
    std::vector<double> cb(nF), sj(nF); // cos of the bin averaged over its width, sin at its centre
    for (int jf = 0; jf < nF; jf++){
        const double lo = (kBlockPhiLo + jf * dPh) / rad, hi = (kBlockPhiLo + (jf + 1) * dPh) / rad;
        cb[jf] = (std::sin(hi) - std::sin(lo)) / (hi - lo); sj[jf] = std::sin(0.5 * (lo + hi));
    }
    const auto chi2At = [&](double p, double* n0out){
        double n0 = 0; for (int jf = 0; jf < nF; jf++) n0 += cnt[jf]; n0 /= nF;
        if (n0 <= 0) return 0.0;
        const auto var = [&](int jf, double n0v){const double sl = n0v * p * A * sj[jf]; return std::max(cnt[jf], 1.0) + sl * sl * sx[jf] * sx[jf];};
        for (int it = 0; it < 3; it++){
            double num = 0, den = 0;
            for (int jf = 0; jf < nF; jf++){const double g = 1 + p * A * cb[jf], v = var(jf, n0); num += cnt[jf] * g / v; den += g * g / v;}
            if (den > 0) n0 = num / den;
        }
        double tot = 0;
        for (int jf = 0; jf < nF; jf++){const double g = 1 + p * A * cb[jf], r = cnt[jf] - n0 * g; tot += r * r / var(jf, n0);}
        if (n0out) *n0out = n0;
        return tot;
    };
    const int nSc = 1001;
    std::vector<double> xs(nSc), c2(nSc);
    int im = 0;
    for (int k = 0; k < nSc; k++){xs[k] = -1.0 + 2.0 * k / (nSc - 1); c2[k] = chi2At(xs[k], nullptr); if (c2[k] < c2[im]) im = k;}
    const double c2min = c2[im];
    double pLo = xs[0], pHi = xs[nSc - 1];
    for (int k = im; k > 0; k--) if (c2[k - 1] - c2min > 1.0){pLo = xs[k - 1] + (xs[k] - xs[k - 1]) * (c2[k - 1] - c2min - 1.0) / (c2[k - 1] - c2[k]); break;}
    for (int k = im; k < nSc - 1; k++) if (c2[k + 1] - c2min > 1.0){pHi = xs[k] + (xs[k + 1] - xs[k]) * (1.0 - (c2[k] - c2min)) / (c2[k + 1] - c2[k]); break;}
    const bool hasSyst = std::isfinite(syst);
    PhiPagesOut out;
    out.p = xs[im]; out.err = 0.5 * (pHi - pLo); out.chi2 = c2min; out.ndf = nF - 2; out.syst = hasSyst ? syst : 0.0; // ndf: the bins less N_0 and P
    const double tot = std::sqrt(out.err * out.err + out.syst * out.syst);
    out.pull = tot > 0 ? (out.p - pTrue) / tot : 0.0;
    double n0v = 0;
    chi2At(out.p, &n0v);
    printf(">>> chi2 fit in 36 phi bins (%s), P = %.4f +- %.4f (stat) +- %.4f (syst), pull %+.2f, chi2 / ndf = %.1f / %d, N_0 = %.1f, A_avg = %+.4f\n", cutText.c_str(), out.p, out.err, out.syst, out.pull, c2min, out.ndf, n0v, A);
    // page 1 in the style of the phi fit pages of F9 (1_phiBlock_cosfit_CE.pdf): the counts as an orange histogram with error bars, the black fit, the dotted mean line, the header lines with the bold P line and the fit results box
    TCanvas c2d("cChi2d", "chi2 fit in phi bins", 1000, 600);
    c2d.SetRightMargin(0.25); c2d.SetTopMargin(0.17);
    const std::vector<double>& dProj = cnt;
    double n0Tot = n0v, n0A = n0v * A, nEnt = 0; // n0A: N_0 A_avg (the amplitude of the fit curve)
    for (int jf = 0; jf < nF; jf++) nEnt += cnt[jf];
    double yTop = 0; for (int jf = 0; jf < nF; jf++) yTop = std::max(yTop, dProj[jf] + std::sqrt(dProj[jf]));
    TH1D hP("hChi2dP", "", nF, kBlockPhiLo, kBlockPhiHi);
    for (int jf = 0; jf < nF; jf++){hP.SetBinContent(jf + 1, dProj[jf]); hP.SetBinError(jf + 1, std::sqrt(std::max(dProj[jf], 1.0)));}
    hP.SetStats(0); hP.SetLineColor(CbCE()); hP.SetLineWidth(1);
    hP.SetTitle(";#phi est n frame (degrees);Count"); hP.SetMinimum(0); hP.SetMaximum(1.1 * yTop);
    hP.Draw("HIST E");
    TF1 f2("fChi2d", "[0] + [1] * cos(x * TMath::Pi() / 180)", kBlockPhiLo, kBlockPhiHi);
    f2.SetParameters(n0Tot, out.p * n0A); f2.SetLineColor(kBlack); f2.SetLineWidth(3); f2.Draw("same");
    TLine mean2(kBlockPhiLo, n0Tot, kBlockPhiHi, n0Tot); mean2.SetLineStyle(3); mean2.SetLineWidth(2); mean2.Draw("same");
    TLatex t2; t2.SetNDC(); t2.SetTextSize(0.028);
    std::vector<std::string> hd1 = {"#chi^{2} fit  N(#phi) = N_{0} (1 + P #upoint A_{avg} #upoint cos#phi), 36 bins of 10 deg, horizontal bar of every bin in the error", Form("A_{avg} = %.5f #pm %.5f", A, errA)};
    for (const std::string& l : phierr::Wrap(cutText, 110)) hd1.push_back(l);
    hd1.push_back(hasSyst ? Form("#bf{P = %.3f #pm %.3f (stat) #pm %.3f (syst)}, pull %+.1f (total error %.3f), #chi^{2} / ndf = %.1f / %d", out.p, out.err, out.syst, out.pull, tot, c2min, out.ndf)
                                      : Form("#bf{P = %.3f #pm %.3f (stat)}, pull %+.1f, #chi^{2} / ndf = %.1f / %d", out.p, out.err, out.pull, c2min, out.ndf));
    phierr::Header(c2d, t2, hd1);
    TPaveText box(0.76, 0.58, 0.995, 0.83, "NDC"); box.SetFillColor(0); box.SetBorderSize(1); box.SetTextAlign(12); box.SetTextSize(0.026);
    box.AddText("#bf{Fit results}");
    box.AddText(Form("Entries  %.0f", nEnt)); box.AddText(Form("N0 (mean per bin)  %.1f", n0Tot)); box.AddText(Form("P  %.4f #pm %.4f", out.p, out.err)); box.AddText(Form("A  %.4f #pm %.4f", A, errA)); box.AddText(Form("#chi^{2} / ndf  %.1f / %d", c2min, out.ndf));
    box.Draw();
    { // the numbers of the pages
        std::string rows = phierr::Row("P", out.p, out.err) + phierr::Row("syst", hasSyst ? out.syst : NAN) + phierr::Row("pull", out.pull) + phierr::Row("chi2", c2min) + phierr::Row("ndf", out.ndf) + phierr::Row("A_avg", A, errA) + phierr::Row("entries", nEnt) + phierr::Row("N0_mean_per_bin", n0Tot) + phierr::Row("P_true", pTrue);
        for (int jf = 0; jf < nF; jf++) rows += phierr::Row(Form("bin%d_count", jf), cnt[jf]) + phierr::Row(Form("bin%d_horizontal_bar_deg", jf), sx[jf] * rad);
        phierr::WriteCsv(pdf, rows);
    }
    c2d.Print((pdf + "(").c_str());
    // page 2: chi2 against P
    c2d.Clear();
    c2d.SetRightMargin(0.03); c2d.SetTopMargin(0.17);
    const double hw = std::max(0.3, 5 * out.err), xl = std::max(-1.0, out.p - hw), xh = std::min(1.0, out.p + hw);
    TH1D hR("hChi2dR", "", 10, xl, xh);
    hR.SetStats(0); hR.SetTitle(";P;#chi^{2} #minus #chi^{2}_{min}"); hR.SetMinimum(0); hR.SetMaximum(9); hR.Draw("axis");
    TGraph gC2(nSc);
    for (int k = 0; k < nSc; k++) gC2.SetPoint(k, xs[k], c2[k] - c2min);
    gC2.SetLineWidth(3); gC2.SetLineColor(kBlack); gC2.Draw("L same");
    TLine h1l(xl, 1, xh, 1); h1l.SetLineStyle(3); h1l.Draw("same");
    TLine lT(pTrue, 0, pTrue, 9); lT.SetLineColor(kGreen + 2); lT.SetLineWidth(2); if (pTrue > xl && pTrue < xh) lT.Draw("same");
    t2.SetTextSize(0.034);
    t2.DrawLatex(0.13, 0.925, hasSyst ? Form("#bf{P = %.3f #pm %.3f (stat) #pm %.3f (syst)}, pull %+.1f", out.p, out.err, out.syst, out.pull) : Form("#bf{P = %.3f #pm %.3f (stat)}, pull %+.1f", out.p, out.err, out.pull));
    t2.SetTextSize(0.028);
    t2.DrawLatex(0.13, 0.89, Form("#chi^{2} / ndf = %.1f / %d, true P = %.3f (green), dotted line #chi^{2} #minus #chi^{2}_{min} = 1", c2min, out.ndf, pTrue));
    c2d.Print((pdf + ")").c_str());
    return out;
}

// The unbinned fit where the cosine of every track is averaged over its own phi error delta_i (rad) = the combined bar, sqrt(h^2 + b^2) of the est n range half width and the block miss, one value per track. Two versions of the average:
// sin(d) / d (a uniform error in -d to +d) and e^(-d^2 / 2); L_i = 1 + P A_avg cos(phi_i) s(d_i), P from NewtonP, the error 1 / sqrt(-d2 ln L). The fit range is 0 to 360 degree, so the normalization of every track is 1.
// pdf: 2 pages, the fit page of the e^(-d^2 / 2) version and the ln L page of both. A_avg is the A of the sample (A) with its error errA. syst: the baseline syst of the sample (NAN: statistical error only), pBase: the P of
// the plain unbinned fit of the sample the syst belongs to. The syst of a version is sqrt((syst P / pBase)^2 + (P (1 - <s>))^2): the baseline terms scale with P, plus the size of the correction the phi errors make.
// Returns P and error of the e^(-d^2 / 2) version.
inline PhiPagesOut AvgCosPages(const std::vector<PhiTrackIn>& trk, const std::string& pdf, const std::string& cutText, double A, double errA, double pTrue, double syst, double pBase){
    const auto sOf = [](double d){return d > 1e-9 ? (d < TMath::Pi() ? std::sin(d) / d : 0.0) : 1.0;};
    struct Var {const char* name; std::vector<double> ci; double p = 0, err = 0, sMean = 0, lnL0 = 0, syst = 0;};
    Var va[2]; va[0].name = "sin(d) / d"; va[1].name = "gaussian damping";
    for (const PhiTrackIn& q : trk){
        const double dc = std::hypot(q.h1, q.b), cs = std::cos(q.ph * TMath::Pi() / 180.0);
        va[0].ci.push_back(A * sOf(dc) * cs); va[1].ci.push_back(A * std::exp(-0.5 * dc * dc) * cs);
        va[0].sMean += sOf(dc); va[1].sMean += std::exp(-0.5 * dc * dc);
    }
    const bool hasSyst = std::isfinite(syst) && pBase != 0;
    for (Var& v : va){
        double d2last = 0; bool clampedP = false;
        v.p = NewtonP([&](double pp, double& d1, double& d2){d1 = 0; d2 = 0; for (const double c : v.ci){const double qq = 1 + pp * c; d1 += c / qq; d2 -= c * c / (qq * qq);} d2last = d2;}, 1e-10, &clampedP);
        if (clampedP) printf("WARNING avg cos fit (%s), %s: a Newton step was cut at -1 or 1, P = %.4f may sit at the bound and the error 1 / sqrt(-d2 ln L) is a local curvature\n", cutText.c_str(), v.name, v.p);
        v.err = d2last < 0 ? 1 / std::sqrt(-d2last) : 0.0;
        v.sMean /= (double)std::max<size_t>(v.ci.size(), 1);
        v.syst = hasSyst ? std::hypot(syst * v.p / pBase, v.p * (1 - v.sMean)) : 0.0;
        for (const double c : v.ci) v.lnL0 += std::log(1 + v.p * c);
        printf(">>> avg cos fit (%s), %s, P = %.4f +- %.4f (stat) +- %.4f (syst), mean s = %.4f; unbinned fit without the phi errors P = %.4f\n", cutText.c_str(), v.name, v.p, v.err, v.syst, v.sMean, pBase);
    }
    TCanvas cA("cAvgCos", "unbinned fit with the cosine averaged over the phi error", 1000, 600);
    const double nAll = (double)trk.size(), n0A = nAll / 36.0;
    std::vector<double> cnt36(36, 0.0);
    for (const PhiTrackIn& q : trk){const int j = (int)std::floor((q.ph - kBlockPhiLo) / 10.0); if (j >= 0 && j < 36) cnt36[j]++;}
    const Var& v = va[1];
    cA.SetLogy(0); cA.SetRightMargin(0.25); cA.SetTopMargin(0.17);
    TH1D hA("hAvgCos", "", 36, kBlockPhiLo, kBlockPhiHi);
    double yT = 0;
    for (int j = 0; j < 36; j++){hA.SetBinContent(j + 1, cnt36[j]); hA.SetBinError(j + 1, std::sqrt(std::max(cnt36[j], 1.0))); yT = std::max(yT, cnt36[j] + std::sqrt(std::max(cnt36[j], 1.0)));}
    hA.SetStats(0); hA.SetLineColor(CbCE()); hA.SetLineWidth(1);
    hA.SetTitle(";#phi est n frame (degrees);Count"); hA.SetMinimum(0); hA.SetMaximum(1.1 * yT);
    hA.Draw("HIST E");
    TF1 fA("fAvgCos", "[0] * (1 + [1] * [2] * [3] * cos(x * TMath::Pi() / 180))", kBlockPhiLo, kBlockPhiHi);
    fA.SetParameters(n0A, v.p, A, v.sMean); fA.SetLineColor(kBlack); fA.SetLineWidth(3); fA.Draw("same");
    TLine mA(kBlockPhiLo, n0A, kBlockPhiHi, n0A); mA.SetLineStyle(3); mA.SetLineWidth(2); mA.Draw("same");
    TLatex tA; tA.SetNDC(); tA.SetTextSize(0.028);
    const double tot = std::sqrt(v.err * v.err + v.syst * v.syst), pull = tot > 0 ? (v.p - pTrue) / tot : 0.0;
    std::vector<std::string> hd2 = {"unbinned fit, L_{i} = 1 + P A_{avg} cos#phi_{i} e^{#minus#delta#phi_{i}^{2} / 2}, #delta#phi_{i} = the combined bar of the track (rad)", Form("A_{avg} = %.5f #pm %.5f", A, errA)};
    for (const std::string& l : phierr::Wrap(cutText, 110)) hd2.push_back(l);
    hd2.push_back(hasSyst ? Form("#bf{P = %.3f #pm %.3f (stat) #pm %.3f (syst)}, pull %+.1f, mean e^{#minus#delta#phi^{2} / 2} = %.4f", v.p, v.err, v.syst, pull, v.sMean)
                                      : Form("#bf{P = %.3f #pm %.3f (stat)}, pull %+.1f, mean e^{#minus#delta#phi^{2} / 2} = %.4f", v.p, v.err, pull, v.sMean));
    phierr::Header(cA, tA, hd2);
    TPaveText bxA(0.76, 0.58, 0.995, 0.83, "NDC"); bxA.SetFillColor(0); bxA.SetBorderSize(1); bxA.SetTextAlign(12); bxA.SetTextSize(0.026);
    bxA.AddText("#bf{Fit results}"); bxA.AddText(Form("Entries  %.0f", nAll)); bxA.AddText(Form("N0 (mean per bin)  %.1f", n0A)); bxA.AddText(Form("P  %.4f #pm %.4f (stat)", v.p, v.err));
    if (hasSyst) bxA.AddText(Form("syst  %.4f (with #delta#phi_{i})", v.syst));
    bxA.AddText(Form("A  %.4f #pm %.4f", A, errA)); bxA.AddText(Form("<e^{#minus#delta#phi^{2} / 2}>  %.4f", v.sMean));
    bxA.Draw();
    { // the numbers of the pages, both versions of the average
        std::string rows = phierr::Row("entries", nAll) + phierr::Row("A_avg", A, errA) + phierr::Row("P_true", pTrue) + phierr::Row("P_unbinned_without_phi_errors", hasSyst ? pBase : NAN);
        for (const Var& w : va){const std::string n = w.name; rows += phierr::Row("P_" + n, w.p, w.err) + phierr::Row("syst_" + n, hasSyst ? w.syst : NAN) + phierr::Row("mean_s_" + n, w.sMean);}
        phierr::WriteCsv(pdf, rows);
    }
    cA.Print((pdf + "(").c_str());
    // last page: ln L against P of the two versions
    cA.Clear(); cA.SetRightMargin(0.03); cA.SetTopMargin(0.17);
    TH1D hL("hAvgCosL", "", 10, 0.0, 1.0);
    hL.SetStats(0); hL.SetTitle(";P;ln L #minus ln L_{max}"); hL.SetMinimum(-9); hL.SetMaximum(0.5); hL.Draw("axis");
    TGraph gl0(161), gl1(161);
    for (int k = 0; k < 161; k++){
        const double pp = 1.0 * k / 160;
        double l0 = 0, l1 = 0;
        for (const double c : va[0].ci) l0 += std::log(1 + pp * c);
        for (const double c : va[1].ci) l1 += std::log(1 + pp * c);
        gl0.SetPoint(k, pp, l0 - va[0].lnL0); gl1.SetPoint(k, pp, l1 - va[1].lnL0);
    }
    gl0.SetLineColor(kRed + 1); gl0.SetLineWidth(3); gl0.Draw("L same");
    gl1.SetLineColor(kGreen + 2); gl1.SetLineWidth(3); gl1.SetLineStyle(2); gl1.Draw("L same");
    TLine hlA(0, -0.5, 1, -0.5); hlA.SetLineStyle(3); hlA.Draw("same");
    TLine ltA(pTrue, -9, pTrue, 0.5); ltA.SetLineColor(kBlack); ltA.SetLineWidth(2); ltA.Draw("same");
    TLegend lgA(0.5, 0.14, 0.97, 0.32); lgA.SetTextSize(0.028); lgA.SetBorderSize(1);
    lgA.AddEntry(&gl0, Form("sin(#delta#phi) / #delta#phi, P = %.3f #pm %.3f", va[0].p, va[0].err), "l"); lgA.AddEntry(&gl1, Form("e^{#minus#delta#phi^{2} / 2}, P = %.3f #pm %.3f", va[1].p, va[1].err), "l"); lgA.AddEntry(&ltA, "true P", "l"); lgA.Draw();
    TLatex tL; tL.SetNDC(); tL.SetTextSize(0.028);
    std::vector<std::string> hd3 = {"ln L of the unbinned fits with the cosine averaged over the phi error of every track, both versions"};
    for (const std::string& l : phierr::Wrap(cutText + ", dotted line #minus0.5", 110)) hd3.push_back(l);
    phierr::Header(cA, tL, hd3);
    cA.Print((pdf + ")").c_str());
    PhiPagesOut out; out.p = v.p; out.err = v.err; out.syst = v.syst; out.pull = pull;
    return out;
}
