#pragma once
#include <TDirectory.h>
#include <TError.h>
#include <TFile.h>
#include <TFriendElement.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TList.h>
#include <TNamed.h>
#include <TAttLine.h>
#include <TAttFill.h>
#include <TAttMarker.h>
#include <TTree.h>
#include <ROOT/RDataFrame.hxx>

#include <algorithm>
#include <map>
#include <cstdlib>
#include <functional>
#include <regex>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

// Multithreaded replacement for TTree::Draw "goff" and GetEntry loops; rows in entry order
// Friends as "Friend.branch"; needs ROOT::EnableImplicitMT; each call JIT compiles, so batch
// A per-tree-object row filter is ANDed into every call on that object
inline std::map<TTree*, std::string>& RowFilters(){static std::map<TTree*, std::string> m; return m;}
inline void SetRowFilter(TTree* t, const std::string& rows){RowFilters()[t] = rows;}
inline std::string WithRows(TTree* t, const std::string& cut){
    const auto it = RowFilters().find(t);
    if (it == RowFilters().end() || it->second.empty()) return cut;
    return (cut.empty() || cut == "1") ? "(" + it->second + ")" : "(" + it->second + ") && (" + cut + ")";
}

inline std::string ColumnsExpr(TTree* t, std::string expr, std::map<std::string, std::string>& aliases){
    // friend columns are spelled through the alias Friend__branch
    if (t->GetListOfFriends()) for (auto* o : *t->GetListOfFriends()){
        const std::string name = ((TFriendElement*)o)->GetTree()->GetName();
        const std::regex re("\\b" + name + "\\.([A-Za-z_][A-Za-z0-9_]*)");
        for (std::smatch m; std::regex_search(expr, m, re);){
            aliases[name + "__" + m[1].str()] = name + "." + m[1].str();
            expr = m.prefix().str() + name + "__" + m[1].str() + m.suffix().str();
        }
    }
    return expr;
}

#include "FitCore.h" // WithEntryNumber: rdfentry_ is wrong under MT

// filterIn AND the tree object's row filter, friends by alias; "" = no filter
inline std::string CutExpr(TTree* t, const std::string& filterIn, std::map<std::string, std::string>& aliases){
    const std::string filter = WithRows(t, filterIn);
    return filter.empty() ? "" : ColumnsExpr(t, filter, aliases);
}

// one row of the expressions as a single RVecD column; lead (optional) comes first
inline std::string RowList(TTree* t, const std::vector<std::string>& exprs, std::map<std::string, std::string>& aliases, const std::string& lead = ""){
    std::string list = "ROOT::RVecD{" + lead;
    for (const auto& e : exprs) list += std::string(list.back() == '{' ? "" : ", ") + "(double)(" + ColumnsExpr(t, e, aliases) + ")";
    return list + "}";
}

// Base RDataFrame node: friend aliases, entryNo only if needEntry, then the filter
inline ROOT::RDF::RNode BaseNode(TTree* t, const std::map<std::string, std::string>& aliases, const std::string& cut, bool needEntry){
    ROOT::RDataFrame df0(*t);
    ROOT::RDF::RNode df = needEntry ? WithEntryNumber(df0, df0.GetNSlots()) : ROOT::RDF::RNode(df0); // exact entry numbers, before any Filter
    for (const auto& [alias, column] : aliases) df = df.Alias(alias, column);
    if (!cut.empty()) df = df.Filter(cut, "columns filter");
    return df;
}

// collects the RowList column, column by column, on all threads
inline RowCols AggregateRows(ROOT::RDF::RNode df){
    auto rows = df.Aggregate([](RowCols& acc, const ROOT::RVecD& v){RowsAppend(acc, v);}, [](std::vector<RowCols>& slots){RowsMerge(slots);}, "__row", RowCols());
    return std::move(const_cast<RowCols&>(*rows));
}

template <class T = double>
inline std::vector<std::vector<T>> Columns(TTree* t, const std::vector<std::string>& exprs, const std::string& filterIn = ""){
    static_assert(std::is_same<T, double>::value || std::is_same<T, std::string>::value, "Columns: T is double or std::string");
    std::map<std::string, std::string> aliases;
    const std::string cut = CutExpr(t, filterIn, aliases);
    if constexpr (std::is_same<T, double>::value){
        // one row per entry, then one sort of entry numbers orders every column
        const std::string list = RowList(t, exprs, aliases, "(double)entryNo");
        RowCols all = AggregateRows(BaseNode(t, aliases, cut, true).Define("__row", list));
        all.resize(exprs.size() + 1);
        const size_t nr = all[0].size();
        std::vector<size_t> order(nr);
        std::iota(order.begin(), order.end(), (size_t)0);
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b){return all[0][a] < all[0][b];});
        std::vector<double>().swap(all[0]);
        std::vector<std::vector<T>> out(exprs.size());
        for (size_t c = 0; c < exprs.size(); c++){
            out[c].reserve(nr);
            for (size_t i : order) out[c].push_back(all[c + 1][i]);
            std::vector<double>().swap(all[c + 1]); // freed column by column
        }
        return out;
    } else {
        using Row = std::pair<ULong64_t, T>; // (entry, value): the entries put the rows of the threads back in order
        std::vector<std::string> defs;
        for (const auto& e : exprs) defs.push_back("std::make_pair((ULong64_t)entryNo, (std::string)(" + ColumnsExpr(t, e, aliases) + "))");
        ROOT::RDF::RNode df = BaseNode(t, aliases, cut, true);
        std::vector<ROOT::RDF::RResultPtr<std::vector<Row>>> taken;
        for (size_t i = 0; i < exprs.size(); i++){
            const std::string col = "tcol" + std::to_string(i);
            df = df.Define(col, defs[i]);
            taken.push_back(df.Take<Row>(col));
        }
        std::vector<std::vector<T>> cols(exprs.size());
        for (size_t i = 0; i < exprs.size(); i++){
            std::vector<Row>& rows = const_cast<std::vector<Row>&>(*taken[i]);
            std::sort(rows.begin(), rows.end(), [](const Row& a, const Row& b){return a.first < b.first;});
            cols[i].reserve(rows.size());
            for (auto& r : rows) cols[i].push_back(std::move(r.second));
        }
        return cols;
    }
}

// Like Columns but rows come back permuted (no entry number, no sort)
// Use only for order independent results; sums can differ in the last digits
inline std::vector<std::vector<double>> ColumnsUnordered(TTree* t, const std::vector<std::string>& exprs, const std::string& filterIn = ""){
    std::map<std::string, std::string> aliases;
    const std::string cut = CutExpr(t, filterIn, aliases);
    const std::string list = RowList(t, exprs, aliases);
    // the entry number only when an expression or the filter names entryNo
    const bool needEntry = list.find("entryNo") != std::string::npos || cut.find("entryNo") != std::string::npos;
    RowCols cols = AggregateRows(BaseNode(t, aliases, cut, needEntry).Define("__row", list));
    cols.resize(exprs.size());
    return cols;
}

// fn(entry, values) runs on all threads at once: write only per-entry slots or lock
template <class F>
inline void ForEachRowMT(TTree* t, const std::vector<std::string>& exprs, const std::string& filterIn, F fn){
    std::map<std::string, std::string> aliases;
    const std::string cut = CutExpr(t, filterIn, aliases);
    const std::string list = RowList(t, exprs, aliases);
    BaseNode(t, aliases, cut, true).Define("__row", list).Foreach([fn](ULong64_t entry, const ROOT::RVecD& v){fn(entry, v);}, {"entryNo", "__row"});
}

// parses "y:x>>name(nx,lo,hi[,ny,lo,hi])": exprs in Draw order (y first)
struct DrawSpec {std::vector<std::string> exprs; std::string target;};
inline DrawSpec SplitDraw(const std::string& drawExpr){
    DrawSpec d;
    const size_t arrow = drawExpr.find(">>");
    const std::string e = drawExpr.substr(0, arrow);
    if (arrow != std::string::npos) d.target = drawExpr.substr(arrow + 2);
    int depth = 0; std::string cur;
    for (size_t i = 0; i < e.size(); i++){
        const char c = e[i];
        if (c == '(' || c == '[') depth++;
        if (c == ')' || c == ']') depth--;
        if (c == ':' && e[i + 1] == ':'){cur += "::"; i++; continue;} // TMath::Pi()
        if (c == ':' && depth == 0){d.exprs.push_back(cur); cur.clear(); continue;}
        cur += c;
    }
    d.exprs.push_back(cur);
    return d;
}

// empty TH1F/TH2F from "name(bins)" as TTree::Draw makes it; nullptr without binning
inline TH1* MakeHist(const std::string& target){
    const size_t open = target.find('(');
    if (open == std::string::npos || target.back() != ')'){Error("MakeHist", "no binning in %s", target.c_str()); return nullptr;}
    const std::string name = target.substr(0, open);
    std::vector<double> a;
    for (size_t p = open + 1; p < target.size();){
        size_t q = target.find_first_of(",)", p);
        a.push_back(std::atof(target.substr(p, q - p).c_str()));
        p = q + 1;
    }
    delete gDirectory->Get(name.c_str());
    if (a.size() == 3) return new TH1F(name.c_str(), name.c_str(), (int)a[0], a[1], a[2]);
    if (a.size() == 6) return new TH2F(name.c_str(), name.c_str(), (int)a[0], a[1], a[2], (int)a[3], a[4], a[5]);
    Error("MakeHist", "binning of %s is not 3 or 6 numbers", target.c_str());
    return nullptr;
}

// GetEntries(cut) on all threads, honoring friends; "" or "1" = all
// CountsMT and HistsMT are memoized (file, tree, entries, friends, expression)
inline std::string MemoKey(TTree* t, const std::string& s){
    std::string k = std::string(t->GetCurrentFile() ? t->GetCurrentFile()->GetName() : "") + "|" + t->GetName() + "|" + std::to_string(t->GetEntries());
    if (t->GetListOfFriends()) for (auto* o : *t->GetListOfFriends()) k += std::string("|fr:") + ((TFriendElement*)o)->GetTree()->GetName();
    return k + "|" + s;
}

// counts of several cuts in one event loop, memoized
inline std::vector<Long64_t> CountsMT(TTree* t, const std::vector<std::string>& cutsIn){
    std::vector<std::string> cuts;
    for (const auto& c : cutsIn) cuts.push_back(WithRows(t, c));
    static std::map<std::string, Long64_t> memo;
    const auto isAll = [](const std::string& c){return c.empty() || c == "1";};
    std::vector<std::string> keys, todo, todoCuts; // todo, todoCuts: key and cut of the cuts that are not in the memo, each once
    for (const auto& c : cuts){
        keys.push_back(MemoKey(t, isAll(c) ? "" : c));
        if (!memo.count(keys.back()) && std::find(todo.begin(), todo.end(), keys.back()) == todo.end()){todo.push_back(keys.back()); todoCuts.push_back(c);}
    }
    if (!todo.empty()){
        std::map<std::string, std::string> aliases;
        std::vector<std::string> expr; // the column expression of each todo cut ("" = no filter)
        for (const auto& c : todoCuts) expr.push_back(isAll(c) ? "" : ColumnsExpr(t, c, aliases));
        bool needEntry = false;
        for (const auto& e : expr) needEntry = needEntry || e.find("entryNo") != std::string::npos;
        ROOT::RDF::RNode df = BaseNode(t, aliases, "", needEntry); // a count does not depend on the entry order
        std::vector<ROOT::RDF::RResultPtr<ULong64_t>> res;
        for (const auto& e : expr) res.push_back((e.empty() ? df : df.Filter(e, "count filter")).Count()); // lazy: the first GetValue runs the loop for all of them
        for (size_t j = 0; j < todo.size(); j++) memo[todo[j]] = (Long64_t)res[j].GetValue();
    }
    std::vector<Long64_t> out;
    for (const auto& k : keys) out.push_back(memo.at(k));
    return out;
}
inline Long64_t CountMT(TTree* t, const std::string& cut = ""){return CountsMT(t, {cut})[0];}

// TTree::Draw "goff" as one MT loop; returns the TH1F/TH2F, not drawn
// HistsMT: several in one loop (names must differ); mean/RMS can differ in last digits
inline std::vector<TH1*> HistsMT(TTree* t, const std::vector<std::pair<std::string, std::string>>& reqsIn){
    std::vector<std::pair<std::string, std::string>> reqs;
    for (const auto& [drawExpr, cut] : reqsIn) reqs.emplace_back(drawExpr, WithRows(t, cut));
    // memo hit returns a clone, no event loop
    static std::map<std::string, TH1*> memo;
    struct Req {DrawSpec spec; std::string cut, key; std::vector<std::string> defs; std::function<TH1*()> result;}; // a memo hit leaves spec, cut and defs empty
    std::map<std::string, std::string> aliases;
    std::vector<Req> req(reqs.size());
    std::vector<TH1*> hs;
    for (size_t j = 0; j < reqs.size(); j++){
        const auto& [drawExpr, cut] = reqs[j];
        Req& q = req[j];
        const DrawSpec spec = SplitDraw(drawExpr);
        q.key = MemoKey(t, drawExpr + "\x1f" + (cut == "1" ? "" : cut));
        const auto hit = memo.find(q.key);
        if (hit != memo.end()){
            const std::string name = spec.target.substr(0, spec.target.find('('));
            delete gDirectory->Get(name.c_str());
            TH1* c = (TH1*)hit->second->Clone(name.c_str());
            c->SetDirectory(gDirectory);
            hs.push_back(c);
            continue;
        }
        q.spec = spec;
        hs.push_back(MakeHist(spec.target));
        q.cut = cut.empty() || cut == "1" ? "" : ColumnsExpr(t, cut, aliases);
        for (const auto& e : spec.exprs) q.defs.push_back("(double)(" + ColumnsExpr(t, e, aliases) + ")");
    }
    bool needEntry = false;
    for (const Req& q : req){
        needEntry = needEntry || q.cut.find("entryNo") != std::string::npos;
        for (const auto& d : q.defs) needEntry = needEntry || d.find("entryNo") != std::string::npos;
    }
    ROOT::RDF::RNode df = BaseNode(t, aliases, "", needEntry); // bin contents do not depend on the entry order
    for (size_t j = 0; j < reqs.size(); j++){
        TH1* h = hs[j];
        Req& q = req[j];
        if (!h || q.spec.exprs.empty()) continue; // no binning, or from the memo
        ROOT::RDF::RNode d = df;
        if (!q.cut.empty()) d = d.Filter(q.cut, "hist filter");
        const std::string col = "hcol" + std::to_string(j) + "_";
        for (size_t i = 0; i < q.defs.size(); i++) d = d.Define(col + std::to_string(i), q.defs[i]);
        const std::string modelName = std::string(h->GetName()) + "_mt";
        const TAxis* x = h->GetXaxis();
        const TAxis* y = h->GetYaxis();
        // q.result: the first call runs the event loop of every booked histogram
        if (q.spec.exprs.size() == 1 && h->GetDimension() == 1){
            auto r = d.Histo1D(ROOT::RDF::TH1DModel(modelName.c_str(), "", h->GetNbinsX(), x->GetXmin(), x->GetXmax()), col + "0");
            q.result = [r]() mutable {return (TH1*)r->Clone();}; // mutable: operator-> of a result pointer is not const
        } else if (q.spec.exprs.size() == 2 && h->GetDimension() == 2){
            auto r = d.Histo2D(ROOT::RDF::TH2DModel(modelName.c_str(), "", h->GetNbinsX(), x->GetXmin(), x->GetXmax(),
                                                    h->GetNbinsY(), y->GetXmin(), y->GetXmax()), col + "1", col + "0"); // x is the last expression of the Draw string
            q.result = [r]() mutable {return (TH1*)r->Clone();};
        } else Error("HistMT", "%s: %zu expressions for a %dD histogram", reqs[j].first.c_str(), q.spec.exprs.size(), h->GetDimension());
    }
    for (size_t j = 0; j < reqs.size(); j++){
        TH1* h = hs[j];
        if (!h || !req[j].result) continue;
        TH1* s = req[j].result();
        s->SetDirectory(nullptr);
        for (int i = 0; i < h->GetNcells(); i++) h->SetBinContent(i, s->GetBinContent(i)); // SetBinContent, not Add: Add would turn Sumw2 on and the plot would show error bars
        double stats[13] = {0};
        s->GetStats(stats);
        h->PutStats(stats);
        h->SetEntries(s->GetEntries());
        delete s;
        t->TAttLine::Copy(*(TAttLine*)h); t->TAttFill::Copy(*(TAttFill*)h); t->TAttMarker::Copy(*(TAttMarker*)h);
        TH1* keep = (TH1*)h->Clone((std::string(h->GetName()) + "_memo").c_str()); // before the caller changes h
        keep->SetDirectory(nullptr);
        memo[req[j].key] = keep;
    }
    return hs;
}
inline TH1* HistMT(TTree* t, const std::string& drawExpr, const std::string& cut = ""){return HistsMT(t, {{drawExpr, cut}})[0];}
