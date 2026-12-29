#pragma once
// Block position maps drawn as one filled square per occupied cell (F1_2, F4)
#include <TAxis.h>
#include <TColor.h>
#include <TH1.h>
#include <TPolyLine.h>

#include <algorithm>
#include <cmath>

// Call after h->Draw("colz") on that pad; halfRange > 0 sets a +-halfRange frame
// Uses TPolyLine: TBox gets a pdf stroke; edges from the bin index so neighbors match
inline void DrawBlockSquares(TH1* h, double halfRange = 0, bool logz = true){
    const double hr = halfRange > 0 ? halfRange : 1e9;
    const double zMax = std::max(2.0, h->GetMaximum());
    const double xLo = h->GetXaxis()->GetXmin(), xW = h->GetXaxis()->GetBinWidth(1), yLo = h->GetYaxis()->GetXmin(), yW = h->GetYaxis()->GetBinWidth(1);
    for (int ix = 1; ix <= h->GetNbinsX(); ix++) for (int iy = 1; iy <= h->GetNbinsY(); iy++){
        const double c = h->GetBinContent(ix, iy);
        if (c < (logz ? 1.0 : 1e-12)) continue;
        const double x1 = std::max(-hr, xLo + (ix - 1) * xW), x2 = std::min(hr, xLo + ix * xW);
        const double y1 = std::max(-hr, yLo + (iy - 1) * yW), y2 = std::min(hr, yLo + iy * yW);
        if (x1 >= x2 || y1 >= y2) continue;
        double bx[5] = {x1, x2, x2, x1, x1}, by[5] = {y1, y1, y2, y2, y1};
        TPolyLine* b = new TPolyLine(5, bx, by);
        const double f = logz ? std::log(c) / std::log(zMax) : c / zMax;
        b->SetFillColor(TColor::GetColorPalette(int(254 * std::min(1.0, std::max(0.0, f))))); b->SetFillStyle(1001);
        b->Draw("f");
    }
    double st[13]; h->GetStats(st); const double ent = h->GetEntries();
    for (int ix = 1; ix <= h->GetNbinsX(); ix++) for (int iy = 1; iy <= h->GetNbinsY(); iy++) h->SetBinContent(ix, iy, 0);
    if (halfRange > 0){h->GetXaxis()->SetLimits(-halfRange, halfRange); h->GetYaxis()->SetLimits(-halfRange, halfRange);}
    h->PutStats(st); h->SetEntries(ent);
    h->SetMinimum(logz ? 1 : 0); h->SetMaximum(zMax);
}
