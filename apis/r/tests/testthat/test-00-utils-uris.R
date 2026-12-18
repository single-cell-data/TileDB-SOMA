test_that("file path construction handles remote URLs", {
  expect_identical(file_path("int_column"), file.path("int_column"))
  expect_identical(
    file_path("int_column", "float_column"),
    file.path("int_column", "float_column")
  )
  expect_identical(
    file_path("s3://my", "bucket", fsep = "\\"),
    "s3://my/bucket"
  )
  expect_identical(
    file_path("tiledb://my", "array", fsep = "\\"),
    "tiledb://my/array"
  )
})

test_that("uri schemes are retrieved", {
  expect_equal(uri_scheme("int_column/float_column"), NULL)
  expect_equal(uri_scheme("/int_column/float_column"), NULL)
  expect_equal(uri_scheme("file://int_column/float_column"), "file")
  expect_equal(uri_scheme("file:///int_column/float_column"), "file")
  expect_equal(uri_scheme("s3://my/bucket"), "s3")
  expect_equal(uri_scheme("tiledb://my/array"), "tiledb")
})

test_that("schemes are removed from uris", {
  expect_equal(
    uri_scheme_remove("int_column/float_column"),
    "int_column/float_column"
  )
  expect_equal(
    uri_scheme_remove("/int_column/float_column"),
    "/int_column/float_column"
  )
  expect_equal(
    uri_scheme_remove("file://int_column/float_column"),
    "int_column/float_column"
  )
  expect_equal(
    uri_scheme_remove("file:///int_column/float_column"),
    "/int_column/float_column"
  )
  expect_equal(uri_scheme_remove("s3://my/bucket"), "my/bucket")
  expect_equal(uri_scheme_remove("tiledb://my/array"), "my/array")
  # Only the leading scheme is removed from TileDB Cloud creation URIs
  expect_equal(
    uri_scheme_remove("tiledb://ns/s3://bucket/array"),
    "ns/s3://bucket/array"
  )
})

test_that("relative uris are calculated correctly", {
  expect_equal(
    make_uri_relative("int_column/float_column", "int_column"),
    "float_column"
  )
  expect_equal(
    make_uri_relative("/int_column/float_column", "/int_column"),
    "float_column"
  )
  expect_equal(
    make_uri_relative("file://int_column/float_column", "file://int_column"),
    "float_column"
  )

  # Heterogenous schemes
  expect_equal(
    make_uri_relative("int_column/float_column", "file://int_column"),
    "float_column"
  )
  expect_equal(
    make_uri_relative("file://int_column/float_column", "int_column"),
    "float_column"
  )

  # Expected errors
  expect_error(
    make_uri_relative("file://float_column", "file://int_column/float_column"),
    "Unable to make relative path between URIs with no common parent"
  )

  expect_error(
    make_uri_relative("s3://int_column/float_column", "file://int_column"),
    "Unable to make relative path between URIs with different schemes"
  )
  expect_error(
    make_uri_relative("s3://int_column/float_column", "file://int_column"),
    "Unable to make relative path between URIs with different schemes"
  )
})

test_that("relative uris are calculated for object store uris", {
  expect_equal(
    as.character(make_uri_relative("s3://bucket/soma/ms", "s3://bucket/soma")),
    "ms"
  )
  expect_equal(
    as.character(
      make_uri_relative("s3://bucket/soma/ms/RNA/X", "s3://bucket/soma/")
    ),
    "ms/RNA/X"
  )
  # Same key in a different bucket
  expect_error(
    make_uri_relative("s3://other/soma/ms", "s3://bucket/soma"),
    "Unable to make relative path between URIs with no common parent"
  )
  # Shared prefix but not a child
  expect_error(
    make_uri_relative("s3://bucket/soma-2/ms", "s3://bucket/soma"),
    "Unable to make relative path between URIs with no common parent"
  )
})

test_that("uri_has_parent() requires a matching scheme and parent", {
  expect_true(uri_has_parent("/tmp/soma/ms", "/tmp/soma"))
  expect_true(uri_has_parent("file:///tmp/soma/ms", "/tmp/soma"))
  expect_true(uri_has_parent("s3://bucket/soma/ms/RNA", "s3://bucket/soma/"))
  expect_false(uri_has_parent("/tmp/other/ms", "/tmp/soma"))
  expect_false(uri_has_parent("/tmp/soma-2/ms", "/tmp/soma"))
  expect_false(uri_has_parent("s3://other/soma/ms", "s3://bucket/soma"))
  expect_false(uri_has_parent("s3://bucket/soma/ms", "/bucket/soma"))
  expect_false(uri_has_parent("tiledb://ns/soma/ms", "s3://ns/soma"))
  # A trailing slash on the parent is ignored
  expect_true(uri_has_parent("/tmp/soma/ms", "/tmp/soma/"))
  # A URI is considered to be beneath itself
  expect_true(uri_has_parent("/tmp/soma", "/tmp/soma"))
})

test_that("member_uri() picks relative or absolute URIs", {
  rel <- function(uri) list(uri = uri, relative = TRUE)
  abs <- function(uri) list(uri = uri, relative = FALSE)

  # Default: relative when beneath the parent, absolute otherwise
  expect_identical(member_uri("/tmp/soma/ms", "/tmp/soma"), rel("ms"))
  expect_identical(member_uri("/tmp/soma/a/b", "/tmp/soma"), rel("a/b"))
  expect_identical(member_uri("/tmp/other", "/tmp/soma"), abs("/tmp/other"))
  expect_identical(member_uri("/tmp/soma-2", "/tmp/soma"), abs("/tmp/soma-2"))
  expect_identical(
    member_uri("s3://bucket/soma/ms/RNA/X", "s3://bucket/soma"),
    rel("ms/RNA/X")
  )
  expect_identical(
    member_uri("s3://other/soma/ms", "s3://bucket/soma"),
    abs("s3://other/soma/ms")
  )
  expect_identical(
    member_uri("s3://bucket/soma/ms", "/tmp/soma"),
    abs("s3://bucket/soma/ms")
  )

  # Default: `file://` URIs and bare paths are interchangeable
  expect_identical(member_uri("file:///tmp/soma/ms", "/tmp/soma"), rel("ms"))
  expect_identical(member_uri("/tmp/soma/ms", "file:///tmp/soma"), rel("ms"))
  # Default: a trailing slash on the parent is ignored
  expect_identical(member_uri("/tmp/soma/ms", "/tmp/soma/"), rel("ms"))
  expect_identical(
    member_uri("s3://bucket/soma/ms", "s3://bucket/soma/"),
    rel("ms")
  )
  # Default: paths relative to the working directory
  expect_identical(member_uri("soma/ms", "soma"), rel("ms"))
  expect_identical(member_uri("other/ms", "soma"), abs("other/ms"))
  # Default: a member with the same URI as its parent
  expect_identical(member_uri("/tmp/soma", "/tmp/soma"), rel("."))

  # Default: TileDB Cloud (v2) URIs are always absolute
  expect_identical(
    member_uri("tiledb://ns/soma/ms", "tiledb://ns/soma"),
    abs("tiledb://ns/soma/ms")
  )
  expect_identical(
    member_uri("tiledb://ns/s3://bucket/soma/ms", "tiledb://ns/s3://bucket/soma"),
    abs("tiledb://ns/s3://bucket/soma/ms")
  )
  expect_identical(
    member_uri("s3://bucket/soma/ms", "tiledb://ns/soma"),
    abs("s3://bucket/soma/ms")
  )

  # Explicit `relative = FALSE` is always absolute
  expect_identical(
    member_uri("/tmp/soma/ms", "/tmp/soma", relative = FALSE),
    abs("/tmp/soma/ms")
  )

  # Explicit `relative = TRUE` errors when a relative URI is not possible
  expect_identical(
    member_uri("s3://bucket/soma/ms", "s3://bucket/soma", relative = TRUE),
    rel("ms")
  )
  # Including for TileDB Cloud creation URIs with an embedded storage URI
  expect_identical(
    member_uri(
      "tiledb://ns/s3://bucket/soma/ms",
      "tiledb://ns/s3://bucket/soma",
      relative = TRUE
    ),
    rel("ms")
  )
  expect_error(
    member_uri(
      "tiledb://ns/s3://bucket/other/ms",
      "tiledb://ns/s3://bucket/soma",
      relative = TRUE
    ),
    "no common parent"
  )
  expect_error(
    member_uri("/tmp/other", "/tmp/soma", relative = TRUE),
    "no common parent"
  )
  expect_error(
    member_uri("s3://bucket/soma/ms", "/tmp/soma", relative = TRUE),
    "different schemes"
  )
  expect_error(member_uri("/tmp/soma/ms", "/tmp/soma", relative = NA))
})
