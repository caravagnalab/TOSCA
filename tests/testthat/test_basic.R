library(testthat)
library(TOSCA)

mutations = exampleData_CNA$Input$Mutations
parameters = exampleData_CNA$Input$Parameters
samples = exampleData_CNA$Input$Samples
therapies = exampleData_CNA$Input$Therapies

test_that("init() returns a TOSCA object", {
  tosca_obj <- init(mutations, parameters, samples, therapies)
  expect_s3_class(tosca_obj, "TOSCA")
})
