context("Testing nhood identifiers and spatial FDR weights when nhoods are removed")
library(miloR)
library(SingleCellExperiment)
library(BiocParallel)

# The GLM and GLMM paths of testNhoods must label their results with the same, original, nhood
# identifiers when nhoods are removed by subset.nhoods or min.mean, and graphSpatialFDR must be
# given the same nhoods as the p-values.

set.seed(42)
n.cells <- 500
n.samples <- 10
ux <- matrix(rpois(20 * n.cells, 5), ncol=n.cells)
vx <- log2(ux + 1)
pca <- prcomp(t(vx))
milo <- Milo(SingleCellExperiment(assays=list(counts=ux, logcounts=vx), reducedDims=SimpleList(PCA=pca$x)))
milo <- suppressMessages(buildGraph(milo, k=15, d=10, transposed=TRUE))
milo <- suppressMessages(makeNhoods(milo, k=15, d=10, prop=0.3))
milo <- suppressMessages(calcNhoodDistance(milo, d=10))
meta <- data.frame(Sample=rep(paste0("S", seq_len(n.samples)), each=n.cells/n.samples))
milo <- countCells(milo, meta.data=meta, samples="Sample")

dd <- data.frame(Cond=rep(c(0, 1), n.samples/2), Batch=rep(paste0("B", 1:5), each=2))
rownames(dd) <- paste0("S", seq_len(n.samples))

n.nh <- nrow(nhoodCounts(milo))
# remove a scattered set, as a contiguous one at the end would not expose renumbering
keep <- rep(TRUE, n.nh)
keep[c(2, 5, 6)] <- FALSE

# force=TRUE as the minimum sample size is not relevant to the nhood identifiers
runGLMM <- function(...){
    suppressWarnings(suppressMessages(
        testNhoods(milo, design=~Cond + (1|Batch), design.df=dd, glmm.solver="Fisher",
                   force=TRUE, BPPARAM=SerialParam(), ...)))
}

runGLM <- function(...){
    suppressWarnings(suppressMessages(
        testNhoods(milo, design=~Cond, design.df=dd, BPPARAM=SerialParam(), ...)))
}

test_that("GLM and GLMM return the original nhood identifiers with subset.nhoods", {
    glm.res <- runGLM(fdr.weighting="graph-overlap", subset.nhoods=keep)
    glmm.res <- runGLMM(fdr.weighting="graph-overlap", subset.nhoods=keep)

    expect_identical(as.integer(glm.res$Nhood), which(keep))
    expect_identical(as.integer(glmm.res$Nhood), which(keep))

    # numeric and logical subsets are equivalent
    num.res <- runGLMM(fdr.weighting="graph-overlap", subset.nhoods=which(keep))
    expect_identical(num.res$Nhood, glmm.res$Nhood)
})

test_that("GLM and GLMM return the original nhood identifiers with min.mean", {
    nh.means <- rowMeans(nhoodCounts(milo))
    min.mean <- unname(quantile(nh.means, 0.3))
    expected <- unname(which(nh.means >= min.mean))
    # the test is only informative if a nhood other than the last is removed
    expect_false(identical(expected, seq_along(expected)))

    glm.res <- runGLM(fdr.weighting="graph-overlap", min.mean=min.mean)
    glmm.res <- runGLMM(fdr.weighting="graph-overlap", min.mean=min.mean)
    expect_identical(as.integer(glm.res$Nhood), expected)
    expect_identical(as.integer(glmm.res$Nhood), expected)
})

test_that("Nhood identifiers are unchanged if no nhoods are removed", {
    glmm.res <- runGLMM(fdr.weighting="graph-overlap")
    expect_identical(as.integer(glmm.res$Nhood), seq_len(n.nh))
})

test_that("Spatial FDR weights are computed from the nhoods that were tested", {
    for(weighting in c("graph-overlap", "k-distance", "max", "neighbour-distance")){
        for(res in list(runGLM(fdr.weighting=weighting, subset.nhoods=keep),
                        runGLMM(fdr.weighting=weighting, subset.nhoods=keep))){
            fdr <- function(nh) graphSpatialFDR(x.nhoods=nhoods(milo)[, nh], graph=graph(milo), weighting=weighting,
                                                k=15, pvalues=res$PValue, indices=nhoodIndex(milo)[nh],
                                                distances=nhoodDistances(milo), reduced.dimensions=reducedDim(milo, "PCA"))
            expect_equal(res$SpatialFDR, fdr(keep), info=weighting)
        }
    }

    # weights from all nhoods give a different answer, so the test can detect the error
    res <- runGLM(fdr.weighting="graph-overlap", subset.nhoods=keep)
    wrong <- graphSpatialFDR(x.nhoods=nhoods(milo), graph=graph(milo), weighting="graph-overlap", pvalues=res$PValue)
    expect_false(isTRUE(all.equal(res$SpatialFDR, wrong)))
})

test_that("Annotation and plotting of a subset use the nhoods that were tested", {
    milo <- suppressMessages(buildNhoodGraph(milo))
    colData(milo)$CellType <- factor(rep(letters[1:5], length.out=ncol(milo)))
    full <- annotateNhoods(milo, runGLM(fdr.weighting="graph-overlap"), "CellType")

    for(res in list(runGLM(fdr.weighting="graph-overlap", subset.nhoods=keep),
                    runGLMM(fdr.weighting="graph-overlap", subset.nhoods=keep))){
        anno <- annotateNhoods(milo, res, "CellType", subset.nhoods=keep)
        expect_equal(anno$CellType, full$CellType[keep])
        expect_equal(anno$CellType_fraction, full$CellType_fraction[keep])

        # each node has the logFC of the nhood with that index cell
        p <- suppressWarnings(suppressMessages(
            plotNhoodGraphDA(milo, res, alpha=1, layout="PCA", subset.nhoods=keep)))
        index <- unlist(nhoodIndex(milo))[res$Nhood]
        expect_setequal(as.integer(p$data$name), index)
        expect_equal(p$data$colour_by, res$logFC[match(as.integer(p$data$name), index)])
    }
})
