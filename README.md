
# welfareNet: Dependency network analysis for animal behaviour and welfare researchers.
welfareNet is an R package that implements various forms of dependency network analysis. It's focus is on zero-order dependence networks 
where the dependence defining the edges can be distance correlation, Pearson, Spearman, or Kendall correlation. These networks can be 
analysed as weighted or unweighted, in either a Frequentist framework or Bayesian Fuzzy framework. Independent networks can also be compared,
again in either Frequentist comparison of weighted saturated networks, or under a Fuzzy framework comparing unweighted network structures. 

# Installation
You can install the developmental version from Github using the remotes R package as follows:

```
# install remotes if needed
install.packages("remotes")

# now install welfareNet
remotes::install_github("TomRow90/welfareNet")
```
