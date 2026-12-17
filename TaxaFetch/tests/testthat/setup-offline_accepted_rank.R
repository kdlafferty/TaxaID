# col-pool-families (12-17): get_keys_from_context() now reads a synonym's accepted rank from GBIF (.gkfc_accepted_rank). Tests are
# offline: every test that matches a synonym without mocking that lookup gets NA (plus the classed warning), never a network call.
# test-gkfc_accepted_rank.R mocks it locally, which overrides this.
testthat::local_mocked_bindings(.gkfc_accepted_rank = function(key, taxonomy, ...) NA_character_, .package = "TaxaFetch",
                                .env = testthat::teardown_env())
