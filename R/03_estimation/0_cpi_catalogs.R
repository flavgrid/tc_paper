# ============================================================================
# make_cpi_catalogs.R
# ----------------------------------------------------------------------------
# One-off. Writes the three CPI catalogs to est_inputs/. Re-run only when a
# category is added, relabelled, or dropped.
#
# Labels are COICOP 2018 descriptions - they exist nowhere in the CPI CSVs,
# so unlike the wind/rain catalogs this one cannot be generated from the data.
# ============================================================================

library(data.table)
source("config.R")
EST_DIR <- EST_IN

mk_cpi <- function(name, label)
  data.table(name = name, label = label)

# -- 1. all_cpi_panel.csv ----------------------------------------------------
# cat_12 is dropped in A_setup.R. Reason not recorded - document it here.
cpi_main <- mk_cpi(
  c("cat_0", "cat_1", "cat_2", "cat_3", "cat_4", "cat_5", "cat_6",
    "cat_7", "cat_8", "cat_9", "cat_10", "cat_11", "cat_13", "cat_1_1"),
  c("All items (headline CPI)",
    "Food and non-alcoholic beverages",
    "Alcoholic beverages and tobacco",
    "Clothing and footwear",
    "Housing, water, electricity, gas and other fuels",
    "Furnishings, household equipment and routine household maintenance",
    "Health",
    "Transport",
    "Information and communication",
    "Recreation, sport and culture",
    "Education services",
    "Restaurants and accommodation services",
    "Personal care, and miscellaneous goods and services",
      "Food (sub-category 1.1, kept alongside the main categories)")
)

# -- 2. food_decomp_panel.csv ------------------------------------------------
cpi_food <- mk_cpi(
  sprintf("cat_1_1_%d", 1:9),
  c("Cereals and cereal products",
    "Meat and other parts of slaughtered land animals",
    "Fish and other seafood",
    "Milk, other dairy products and eggs",
    "Oils and fats",
    "Fruits and nuts",
    "Vegetables, tubers, plantains, cooking bananas and pulses",
    "Sugar, confectionery and desserts",
    "Ready-made food and other food products n.e.c.")
)

# -- 3. M0025R_cpi.csv -------------------------------------------------------
# Empty until the category list from the description file is available.
cpi_other <- mk_cpi(character(0), character(0))

fwrite(cpi_main,  file.path(EST_DIR, "catalog_cpi_main.csv"))
fwrite(cpi_food,  file.path(EST_DIR, "catalog_cpi_food.csv"))
fwrite(cpi_other, file.path(EST_DIR, "catalog_cpi_other.csv"))

cat(sprintf("Written: %d / %d / %d rows\n",
            nrow(cpi_main), nrow(cpi_food), nrow(cpi_other)))



mk <- function(name, label, level, parent, group)
  data.table(name = name, label = label, level = level,
             parent = parent, group = group)

cpi_food3 <- rbindlist(list(
  
  mk("c01_1",      "Food",                                              1, "",       "agg"),
  
  # -- 01.1.1 cereals --------------------------------------------------------
  mk("c01_1_1",    "Cereals and cereal products",                       2, "",       "agg"),
  mk("c01_1_1_1",  "Cereals",                                           3, "c01_1_1","agg"),
  mk("c01_1_1_12", "Rice",                                              3, "c01_1_1","storable"),
  mk("c01_1_1_16", "Corn",                                              3, "c01_1_1","storable"),
  mk("c01_1_1_20", "Flour, bread, bakery products and pasta",           3, "c01_1_1","storable"),
  
  # -- 01.1.2 meat -----------------------------------------------------------
  mk("c01_1_2",    "Meat and other parts of slaughtered land animals",  2, "",       "agg"),
  mk("c01_1_2_2",  "Meat, fresh, chilled or frozen",                    3, "c01_1_2","fresh"),
  mk("c01_1_2_5",  "Meat, offal and other parts, preserved",            3, "c01_1_2","storable"),
  
  # -- 01.1.3 fish -----------------------------------------------------------
  mk("c01_1_3",    "Fish and other seafood",                            2, "",       "agg"),
  mk("c01_1_3_1",  "Fish, live, fresh, chilled or frozen",              3, "c01_1_3","fresh"),
  mk("c01_1_3_2",  "Fish, dried, salted, in brine or smoked",           3, "c01_1_3","storable"),
  mk("c01_1_3_3",  "Fish preparations",                                 3, "c01_1_3","storable"),
  mk("c01_1_3_4",  "Other seafood, live, fresh, chilled or frozen",     3, "c01_1_3","fresh"),
  
  # -- 01.1.4 dairy and eggs -------------------------------------------------
  mk("c01_1_4",    "Milk, other dairy products and eggs",               2, "",       "agg"),
  mk("c01_1_4_8",  "Eggs",                                              3, "c01_1_4","fresh"),
  
  # -- 01.1.5 oils and fats --------------------------------------------------
  mk("c01_1_5",    "Oils and fats",                                     2, "",       "agg"),
  mk("c01_1_5_1",  "Vegetable oils",                                    3, "c01_1_5","storable"),
  
  # -- 01.1.6 fruits and nuts ------------------------------------------------
  mk("c01_1_6",    "Fruits and nuts",                                   2, "",       "agg"),
  mk("c01_1_6_1",  "Dates, figs and tropical fruits, fresh",            3, "c01_1_6","fresh"),
  mk("c01_1_6_8",  "Nuts, in shell or shelled",                         3, "c01_1_6","storable"),
  
  # -- 01.1.7 vegetables -----------------------------------------------------
  mk("c01_1_7",    "Vegetables, tubers, plantains and pulses",          2, "",       "agg"),
  mk("c01_1_7_1",  "Leafy or stem vegetables, fresh or chilled",        3, "c01_1_7","fresh"),
  mk("c01_1_7_2",  "Fruit-bearing vegetables, fresh or chilled",        3, "c01_1_7","fresh"),
  mk("c01_1_7_4",  "Other vegetables, fresh or chilled",                3, "c01_1_7","fresh"),
  
  # -- 01.1.8 sugar and confectionery ---------------------------------------
  mk("c01_1_8",    "Sugar, confectionery and desserts",                 2, "",       "agg"),
  mk("c01_1_8_1",  "Cane and beet sugar",                               3, "c01_1_8","storable"),
  mk("c01_1_8_6",  "Ice, ice cream and sorbet",                         3, "c01_1_8","storable"),
  mk("c01_1_8_9",  "Other sugar confectionery and desserts n.e.c.",     3, "c01_1_8","storable"),
  
  # -- 01.1.9 ready-made and other -------------------------------------------
  mk("c01_1_9",    "Ready-made food and other food products n.e.c.",    2, "",       "agg"),
  mk("c01_1_9_3",  "Salt, condiments and sauces",                       3, "c01_1_9","storable"),
  mk("c01_1_9_4",  "Spices, culinary herbs and seeds",                  3, "c01_1_9","mixed")
))

fwrite(cpi_food3, file.path(EST_DIR, "catalog_cpi_food_sub.csv"))

cat(sprintf("Written %d rows | fresh %d, storable %d, mixed %d, agg %d\n",
            nrow(cpi_food3),
            sum(cpi_food3$group == "fresh"),
            sum(cpi_food3$group == "storable"),
            sum(cpi_food3$group == "mixed"),
            sum(cpi_food3$group == "agg")))
