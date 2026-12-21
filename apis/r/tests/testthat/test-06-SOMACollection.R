test_that("SOMACollection basics", {
  skip_if(!extended_tests())
  uri <- tempfile(pattern = "new-collection")

  # Create an empty collection
  collection <- SOMACollectionCreate(uri)
  expect_equal(collection$uri, uri)
  collection$close()

  # Verify the empty collection is accessible and reads back as empty
  collection <- SOMACollectionOpen(uri)
  expect_true(dir.exists(uri))
  expect_match(
    get_tiledb_object_type(
      collection$uri,
      collection$.__enclos_env__$private$.context$handle
    ),
    "GROUP"
  )
  expect_equal(collection$soma_type, "SOMACollection")
  expect_true(collection$exists())
  expect_equal(collection$length(), 0)
  collection$close()

  # Add a dataframe element to the collection, bypassing add_new_dataframe
  collection <- SOMACollectionOpen(uri, mode = "WRITE")
  dataframe <- create_and_populate_soma_dataframe(file.path(uri, "sdf"))
  collection$set(dataframe, name = "sdf")
  collection$close()

  # Read back the collection
  readback_collection <- SOMACollectionOpen(uri)
  expect_equal(readback_collection$length(), 1)
  readback_dataframe <- readback_collection$get("sdf")
  expect_is(readback_dataframe, "SOMADataFrame")
  readback_dataframe$close()
  readback_collection$close()

  # Add a subcollection to the collection
  subcollection <- SOMACollectionCreate(file.path(uri, "subcollection"))$close()

  collection <- SOMACollectionOpen(uri, mode = "WRITE")
  collection$add_new_collection(subcollection, "subcollection")

  subcollection <- collection$get("subcollection")
  subcollection <- SOMACollectionOpen(subcollection$uri)
  expect_equal(subcollection$soma_type, "SOMACollection")
  expect_true(subcollection$exists())
  subcollection$close()

  # Add another dataframe to the collection, this time using add_new_dataframe
  collection$add_new_dataframe(
    "new_df",
    create_arrow_schema(),
    "int_column",
    domain = list(int_column = c(0, 999))
  )$close()
  df3 <- collection$get("new_df")
  df3 <- SOMADataFrameOpen(df3$uri)
  expect_equal(df3$soma_type, "SOMADataFrame")
  df3$close()

  # Add new DenseNDArray to the collection
  collection$add_new_dense_ndarray(
    "nd_d_arr",
    arrow::int32(),
    shape = c(10, 5)
  )$close()
  arr <- collection$get("nd_d_arr")
  arr <- SOMADenseNDArrayOpen(arr$uri)
  expect_equal(arr$soma_type, "SOMADenseNDArray")
  arr$close()

  # Add new SparseNDArray to the collection
  collection$add_new_sparse_ndarray(
    "nd_s_arr",
    arrow::int32(),
    shape = c(10, 5)
  )$close()
  arr <- collection$get("nd_s_arr")
  arr <- SOMASparseNDArrayOpen(arr$uri)
  expect_equal(arr$soma_type, "SOMASparseNDArray")
  arr$close()

  collection$close()
})

test_that("SOMACollection metadata", {
  uri <- withr::local_tempdir("collection-metadata")
  collection <- SOMACollectionCreate(uri)

  # Check standard soma_type
  expect_equal(collection$soma_type, "SOMACollection")

  # Set metadata with different value types
  md <- list(string_key = "abc", int_key = 42L, float_key = 3.14)
  collection$set_metadata(md)

  # Read individual keys while still open for write
  expect_equal(collection$get_metadata("string_key"), "abc")
  expect_equal(collection$get_metadata("int_key"), 42L)
  expect_equal(collection$get_metadata("float_key"), 3.14)

  # Read all metadata while still open for write
  readmd <- collection$get_metadata()
  expect_equal(readmd[["string_key"]], "abc")
  expect_equal(readmd[["int_key"]], 42L)
  expect_equal(readmd[["float_key"]], 3.14)
  collection$close()

  # Read metadata after reopening for read
  collection <- SOMACollectionOpen(uri)
  expect_equal(collection$soma_type, "SOMACollection")
  readmd <- collection$get_metadata()
  expect_equal(readmd[["string_key"]], "abc")
  expect_equal(readmd[["int_key"]], 42L)
  expect_equal(readmd[["float_key"]], 3.14)

  # Non-existent key returns NULL
  expect_null(collection$get_metadata("no_such_key"))
  collection$close()

  # Overwrite an existing key in a second write session
  collection <- SOMACollectionOpen(uri, mode = "WRITE")
  collection$set_metadata(list(string_key = "xyz"))
  collection$close()

  collection <- SOMACollectionOpen(uri)
  expect_equal(collection$get_metadata("string_key"), "xyz")
  expect_equal(collection$get_metadata("int_key"), 42L)
  collection$close()
})

test_that("SOMACollection timestamped ops", {
  skip_if(!extended_tests())
  # Create a collection @ t0
  uri <- tempfile(pattern = "timestamped-collection")
  collection <- SOMACollectionCreate(uri)
  expect_equal(collection$uri, uri)
  collection$close()
  t0 <- Sys.time()
  Sys.sleep(1.01)

  # add array A with 1 in top-left entry @ t1
  collection <- SOMACollectionOpen(uri, mode = "WRITE")
  collection$add_new_sparse_ndarray(
    "A",
    arrow::int8(),
    shape = c(2, 2)
  )$write(Matrix::sparseMatrix(i = 1, j = 1, x = 1, dims = c(2, 2)))
  collection$close()
  t1 <- Sys.time()
  Sys.sleep(1.01)

  # write 1 into bottom-right of A @ t2
  collection <- SOMACollectionOpen(uri, mode = "WRITE")
  collection$get("A")$write(Matrix::sparseMatrix(
    i = 2,
    j = 2,
    x = 1,
    dims = c(2, 2)
  ))
  collection$close()

  # open A via collection with no timestamp => A should reflect the final state
  collection <- SOMACollectionOpen(uri)
  a <- collection$get("A")$read()$sparse_matrix()$concat()
  expect_equal(sum(a), 2)
  collection$close()

  # open A via collection @ t1 => the last write should not be visible
  collection <- SOMACollectionOpen(uri, tiledb_timestamp = t1)
  expect_true("A" %in% collection$names())
  a <- collection$get("A")$read()$sparse_matrix()$concat()
  ## FIXME(once groups done via C++)  expect_equal(sum(a), 1)
  collection$close()

  # open collection @ t0 => A should not even be there
  collection <- SOMACollectionOpen(uri, tiledb_timestamp = t0)
  expect_false("A" %in% collection$names())
  expect_error(collection$get("A"))
  collection$close()
})

test_that("Platform config and context are respected by add_ methods", {
  skip_if(!extended_tests())
  uri <- tempfile(pattern = "new-collection")

  # Set params in the config and context
  cfg <- PlatformConfig$new()
  cfg$set("tiledb", "test", "int_column", "float_column")
  cfg$get("tiledb", "test", "int_column")

  ctx <- SOMAContext$new(config = c(test_key = "test_value"))

  # Create an empty collection
  collection <- SOMACollectionCreate(
    uri = uri,
    platform_config = cfg,
    context = ctx
  )
  on.exit(collection$close(), add = TRUE, after = FALSE)

  # Add a dataframe element to the collection
  tbl <- create_arrow_table()
  sdf1 <- collection$add_new_dataframe(
    "sdf1",
    tbl$schema,
    "soma_joinid",
    domain = list(soma_joinid = c(0, 999))
  )
  sdf1$write(tbl)

  # Verify the config and context params were inherited
  collection <- collection$reopen("READ")
  expect_equal(
    collection$get("sdf1")$platform_config$get("tiledb", "test", "int_column"),
    "float_column"
  )
  output_config <- collection$get("sdf1")$context$get_config()
  expect_type(output_value <- output_config["test_key"], "character")
  expect_equal(unname(output_value), "test_value")

  # Method-level config params override instance params
  collection <- collection$reopen("WRITE")
  cfg$set("tiledb", "test", "int_column", "string_column")
  sdf2 <- collection$add_new_dataframe(
    key = "sdf2",
    schema = tbl$schema,
    index_column_names = "soma_joinid",
    domain = list(soma_joinid = c(0, 999)),
    platform_config = cfg
  )
  sdf2$write(tbl)

  expect_equal(
    collection$get("sdf2")$platform_config$get("tiledb", "test", "int_column"),
    "string_column"
  )
})

test_that("SOMACollection set() rejects duplicate key in same session", {
  uri <- withr::local_tempdir("collection-dup-key")

  collection <- SOMACollectionCreate(uri)
  withr::defer(collection$close())

  sdf1 <- create_and_populate_soma_dataframe(file.path(uri, "df1"), nrows = 5)
  sdf2 <- create_and_populate_soma_dataframe(file.path(uri, "df2"), nrows = 10)

  collection$set(sdf1, name = "foo")
  expect_true("foo" %in% collection$names())

  expect_error(
    collection$set(sdf2, name = "foo"),
    regexp = "replacing key 'foo' is unsupported"
  )

  expect_true("foo" %in% collection$names())

  # Cannot add_new_* with existing key
  expect_error({
    collection$add_new_sparse_ndarray(
      key = "foo",
      type = arrow::int32(),
      shape = c(15, 15),
    )
  }, regexp = "Member 'foo' already exists")
  collection$close()

  # Verify original sdf1 is still there
  collection <- SOMACollectionOpen(uri)
  expect_s3_class(collection$get("foo"), "SOMADataFrame")
  expect_equal(collection$get("foo")$read()$concat()$num_rows, 5)
})

test_that("SOMACollection set() rejects duplicate key after reopen", {
  uri <- withr::local_tempdir("collection-dup-key-reopen")

  collection <- SOMACollectionCreate(uri)
  withr::defer(collection$close())

  sdf1 <- create_and_populate_soma_dataframe(file.path(uri, "df1"), nrows = 5)
  collection$set(sdf1, name = "foo")
  collection$close()

  sdf2 <- create_and_populate_soma_dataframe(file.path(uri, "df2"), nrows = 10)
  collection <- SOMACollectionOpen(uri, mode = "WRITE")
  expect_true("foo" %in% collection$names())

  expect_error(
    collection$set(sdf2, name = "foo")
  )
  collection$close()

  # Cannot add_new_* with existing key
  collection <- SOMACollectionOpen(uri, mode = "WRITE")
  expect_error({
    collection$add_new_sparse_ndarray(
      key = "foo",
      type = arrow::int32(),
      shape = c(15, 15),
    )
  }, regexp = "Member 'foo' already exists")
  collection$close()

  # Verify original sdf1 is still there
  collection <- SOMACollectionOpen(uri)
  expect_s3_class(collection$get("foo"), "SOMADataFrame")
  expect_equal(collection$get("foo")$read()$concat()$num_rows, 5)
})

test_that("remove() requires DELETE mode", {
  skip_if(!extended_tests())
  uri <- tempfile(pattern = "collection-remove-mode")

  collection <- SOMACollectionCreate(uri)
  collection$close()

  # READ mode: should error
  collection <- SOMACollectionOpen(uri, mode = "READ")
  expect_error(collection$remove("x"), regexp = "delete")
  collection$close()

  # WRITE mode: deprecated WRITE-mode removal was removed in 3.0.0
  collection <- SOMACollectionOpen(uri, mode = "WRITE")
  expect_error(collection$remove("x"), regexp = "delete")
  collection$close()
})

test_that("SOMACollection$is_relative", {
  uri <- withr::local_tempdir("collection-is-relative")
  collection <- SOMACollectionCreate(uri)
  withr::defer(collection$close())

  sdf <- create_and_populate_soma_dataframe(file.path(uri, "sdf"))
  collection$set(sdf, name = "sdf_rel", relative = TRUE)
  collection$set(sdf, name = "sdf_abs", relative = FALSE)
  collection$close()

  collection <- SOMACollectionOpen(uri, mode = "READ")
  collection$names()
  expect_true(collection$is_relative("sdf_rel"))
  expect_false(collection$is_relative("sdf_abs"))
})

test_that("SOMACollection add_new_*() members are relative by default", {
  uri <- withr::local_tempdir("collection-add-new-relative")
  collection <- SOMACollectionCreate(uri)
  withr::defer(collection$close())

  collection$add_new_collection(
    SOMACollectionCreate(file.path(uri, "collection")),
    "collection"
  )$close()
  collection$add_new_dataframe(
    "dataframe",
    schema = arrow::schema(
      arrow::field("soma_joinid", arrow::int64(), nullable = FALSE),
      arrow::field("value", arrow::int32())
    ),
    index_column_names = "soma_joinid",
    domain = list(soma_joinid = c(0L, 100L))
  )$close()
  collection$add_new_dense_ndarray(
    "dense",
    type = arrow::int32(),
    shape = c(10L, 10L)
  )$close()
  collection$add_new_sparse_ndarray(
    "sparse",
    type = arrow::int32(),
    shape = c(10L, 10L)
  )$close()
  collection$close()

  collection <- SOMACollectionOpen(uri, mode = "READ")
  members <- c("collection", "dataframe", "dense", "sparse")
  expect_setequal(collection$names(), members)
  for (member in members) {
    expect_true(collection$is_relative(member), info = member)
    expect_true(collection$get(member)$exists(), info = member)
  }
})

test_that("SOMACollection$set() chooses relative or absolute by default", {
  root <- withr::local_tempdir("collection-set-relative")
  uri <- file.path(root, "collection")
  collection <- SOMACollectionCreate(uri)
  withr::defer(collection$close())

  # Objects stored beneath the collection and outside of it
  inside <- create_and_populate_soma_dataframe(file.path(uri, "inside"))
  nested <- create_and_populate_soma_dataframe(file.path(uri, "a", "nested"))
  outside <- create_and_populate_soma_dataframe(file.path(root, "outside"))
  # Shares a prefix with the collection's URI but is not beneath it
  sibling <- create_and_populate_soma_dataframe(paste0(uri, "-sibling"))

  # Default: relative when the object is beneath the collection
  collection$set(inside, name = "inside")
  collection$set(nested, name = "nested")
  # Default: absolute when the object is not beneath the collection
  collection$set(outside, name = "outside")
  collection$set(sibling, name = "sibling")
  # Explicit values are respected
  collection$set(inside, name = "inside_rel", relative = TRUE)
  collection$set(inside, name = "inside_abs", relative = FALSE)

  # Explicitly requesting a relative URI errors when it is not possible
  expect_error(
    collection$set(outside, name = "outside_rel", relative = TRUE),
    "no common parent"
  )
  expect_error(
    collection$set(inside, name = "invalid", relative = "yes"),
    "'relative' must be TRUE, FALSE, or NULL"
  )
  expect_error(
    collection$set(inside, name = "invalid", relative = NA),
    "'relative' must be TRUE, FALSE, or NULL"
  )
  collection$close()

  collection <- SOMACollectionOpen(uri, mode = "READ")
  expect_setequal(
    collection$names(),
    c("inside", "nested", "outside", "sibling", "inside_rel", "inside_abs")
  )
  expect_true(collection$is_relative("inside"))
  expect_true(collection$is_relative("nested"))
  expect_false(collection$is_relative("outside"))
  expect_false(collection$is_relative("sibling"))
  expect_true(collection$is_relative("inside_rel"))
  expect_false(collection$is_relative("inside_abs"))

  # All members resolve to readable objects
  for (member in collection$names()) {
    expect_s3_class(collection$get(member), "SOMADataFrame")
    expect_equal(collection$get(member)$read()$concat()$num_rows, 10L, info = member)
  }
})
