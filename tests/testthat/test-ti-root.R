# Root rule for hafez_TI: snap to a leaf only along a terminal branch; keep a
# branch point or a node between branch points. Lineages are root-to-leaf
# shortest paths, so they are defined for any root.

## igraph built the way ElPiGraph.R::ConstructGraph builds it: vertex i is node i
toy_graph <- function(edges) {
  g <- igraph::make_empty_graph(n = max(edges), directed = FALSE)
  igraph::V(g)$name <- as.character(seq_len(max(edges)))
  igraph::add_edges(g, as.vector(t(edges)))
}
## a start point sitting on node k
at_node <- function(pos, k) pos[k, ] + 1e-3

test_that("hafez_choose_root applies the terminal-branch rule", {
  skip_if_not_installed("igraph")
  #  1 - 2 - 3 - 4 - 5          branch points 2 and 4, node 3 between them
  #      |       |  \
  #      6       7   8 - 9      node 8 lies on the terminal branch 4-8-9
  g <- toy_graph(rbind(c(1,2), c(2,3), c(3,4), c(4,5), c(2,6), c(4,7), c(4,8), c(8,9)))
  pos <- cbind(c(0, 1, 2, 3, 4, 1, 3, 3.7, 4.4), c(0, 0, 0, 0, 0, -1, -1, 1, 2))

  r <- hafez:::hafez_choose_root(g, pos, at_node(pos, 1))
  expect_equal(r[c("root", "rule", "hops")], list(root = 1L, rule = "leaf", hops = 0L))

  r <- hafez:::hafez_choose_root(g, pos, at_node(pos, 2))
  expect_equal(r[c("root", "rule")], list(root = 2L, rule = "branch_point"))

  r <- hafez:::hafez_choose_root(g, pos, at_node(pos, 3))
  expect_equal(r[c("root", "rule")], list(root = 3L, rule = "interior"))

  r <- hafez:::hafez_choose_root(g, pos, at_node(pos, 8))
  expect_equal(r[c("root", "nearest", "rule", "hops")],
               list(root = 9L, nearest = 8L, rule = "terminal_branch", hops = 1L))
})

test_that("a branch-free chain snaps to the nearer end, and long snaps warn", {
  skip_if_not_installed("igraph")
  g <- toy_graph(cbind(1:9, 2:10))
  pos <- cbind(0:9, 0)
  r <- hafez:::hafez_choose_root(g, pos, at_node(pos, 3))
  expect_equal(r[c("root", "rule", "hops")], list(root = 1L, rule = "terminal_branch", hops = 2L))
  expect_warning(r <- hafez:::hafez_choose_root(g, pos, at_node(pos, 6)), "snapped 4 nodes")
  expect_equal(r$root, 10L)
})

test_that("hafez_choose_root rejects a start point of the wrong width", {
  skip_if_not_installed("igraph")
  g <- toy_graph(rbind(c(1,2), c(2,3)))
  expect_error(hafez:::hafez_choose_root(g, cbind(0:2, 0), c(1, 0, 0)), "coordinates")
})

## a real fitted tree with three arms
fit_tree <- function() {
  set.seed(3)
  n <- 300
  arm <- sample(1:3, n, TRUE); t <- runif(n)
  dirs <- rbind(c(1, 0, 0), c(-0.5, 0.9, 0), c(-0.5, -0.9, 0))
  X <- dirs[arm, ] * (t * 6) + matrix(rnorm(n * 3, sd = 0.25), n)
  df <- data.frame(PC1 = X[, 1], PC2 = X[, 2], PC3 = X[, 3],
                   gate = "x", cell.id = paste0("c", 1:n))
  EPG <- NULL
  invisible(capture.output(suppressMessages(
    EPG <- hafez:::hafez_TI_LINEAR_BRANCH(
      LM_DATA = df, FULL_DATA = df, FEATURES = c("PC1", "PC2", "PC3"),
      CC_PHASE_COLUMN = "gate", BRANCH_TYPE = "tree", NumNodes = 12,
      Lambda = .01, Mu = .01, nReps = 1, ProbPoint = 1,
      MaxNumberOfIterations = 10, Do_PCA = FALSE, verbose = FALSE))))
  list(EPG = EPG, df = df)
}

test_that("leaf roots give exactly the old end2end lineages", {
  skip_if_not_installed("ElPiGraph.R")
  f <- fit_tree(); EPG <- f$EPG
  leaves <- which(igraph::degree(EPG$Tree_Graph) == 1)
  expect_gte(length(leaves), 3)
  for (ROOT in leaves) {
    old <- EPG$Tree_e2e[sapply(EPG$Tree_e2e, function(x) any(x[c(1, length(x))] == ROOT))]
    old <- lapply(old, function(x) if (x[1] == ROOT) names(x) else rev(names(x)))
    new <- hafez:::hafez_lineages_from_root(EPG, OOS_DATA = f$df, FEATURES = c("PC1", "PC2", "PC3"),
                                            ROOT = ROOT, RETURN_OBJECTS = TRUE)
    expect_equal(unname(lapply(new$SelPaths, names)), unname(old))
    expect_equal(ncol(new$myLineageColumns), length(leaves) - 1)
  }
})

test_that("an interior root gives one non-empty lineage per leaf", {
  skip_if_not_installed("ElPiGraph.R")
  f <- fit_tree(); EPG <- f$EPG
  deg <- igraph::degree(EPG$Tree_Graph)
  ROOT <- which(deg >= 3)[1]
  pst <- hafez:::hafez_lineages_from_root(EPG, OOS_DATA = f$df, FEATURES = c("PC1", "PC2", "PC3"),
                                          ROOT = ROOT)
  expect_equal(ncol(pst), sum(deg == 1))
  expect_equal(nrow(pst), nrow(f$df))
  expect_true(all(colSums(!is.na(pst)) > 0))
  expect_true(all(sapply(pst, function(p) min(p, na.rm = TRUE)) == 0))
  expect_error(hafez:::hafez_lineages_from_root(EPG, OOS_DATA = f$df, FEATURES = "PC1", ROOT = 999),
               "ROOT must be")
})
