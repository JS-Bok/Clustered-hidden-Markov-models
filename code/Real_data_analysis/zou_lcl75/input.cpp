// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <fstream>
#include <unordered_map>
#include <vector>
#include <string>

// Each feature file is chr1..22 in order, each chromosome byte-aligned.
// The dictionary is column-major: 29 bytes for all 225 features of one bin.
// [[Rcpp::export]]
Rcpp::List read_chromosome(Rcpp::CharacterVector files, int n, int offset) {
    const int d = files.size(), width = (d+7)/8, nbytes = (n+7)/8;
    if (d==0 || n<=0 || offset<0) Rcpp::stop("Invalid chromosome");
    std::vector<unsigned char> values(size_t(width)*n), input(nbytes);
    for (int j=0; j<d; ++j) {
        std::string file = Rcpp::as<std::string>(files[j]);
        std::ifstream f(file, std::ios::binary);
        f.seekg(offset);
        if (!f.read(reinterpret_cast<char*>(input.data()), nbytes))
            Rcpp::stop("Cannot read column %s",file);
        for (int i=0; i<n; ++i)
            values[size_t(i)*width+j/8] |= ((input[i/8] >> (i%8)) & 1) << (j%8);
        if ((j&31)==0) Rcpp::checkUserInterrupt();
    }
    std::unordered_map<std::string, int> ix;
    Rcpp::IntegerVector ids(n);
    for (int i=0; i<n; ++i) {
        std::string key(reinterpret_cast<char*>(&values[size_t(i)*width]), width);
        ids[i] = ix.emplace(std::move(key),int(ix.size())+1).first->second;
    }
    Rcpp::RawMatrix patterns(width,ix.size());
    for (const auto &it:ix)
        std::copy(it.first.begin(),it.first.end(),patterns.begin()+size_t(it.second-1)*width);
    const auto bg = ix.find(std::string(width,'\0'));
    return Rcpp::List::create(Rcpp::_["patterns"]=patterns, Rcpp::_["ids"]=ids,
                              Rcpp::_["background"]=bg==ix.end()?0:bg->second);
}

// Include occurrences of a chosen pattern even on chromosomes where it never
// occurs twice in succession. Other patterns are omitted only from seeding.
// [[Rcpp::export]]
Rcpp::IntegerVector map_patterns(Rcpp::RawMatrix patterns, Rcpp::RawMatrix seeds) {
    const int w = patterns.nrow();
    if (seeds.nrow()!=w) Rcpp::stop("Pattern widths differ");
    std::unordered_map<std::string,int> lookup;
    for(int j=0;j<seeds.ncol();++j)
        lookup.emplace(std::string(reinterpret_cast<char*>(&seeds(0,j)),w), j+1);
    Rcpp::IntegerVector state(patterns.ncol(), NA_INTEGER);
    for(int j=0;j<patterns.ncol();++j) {
        auto it=lookup.find(std::string(reinterpret_cast<char*>(&patterns(0,j)),w));
        if (it!=lookup.end()) state[j]=it->second;
    }
    return state;
}
