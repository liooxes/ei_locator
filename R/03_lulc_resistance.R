compute_lulc_resistance <- function(lulc, e, field = "Art",
                                    crs = "epsg:2056", res = 1) {
  
  # Resistance values for Swiss Arealstatistik nach Bundesmodell (72 categories)
  # Based on commonly used values in connectivity/landscape ecology literature
  # Lower = more permeable, Higher = more resistant
  resistance_table <- data.frame(
    code = c(
      # --- greenspaces ---
      'humusiert.Acker_Wiese_Weide',
      'humusiert.Gartenanlage',
      'humusiert.Hoch_Flachmoor',
      'humusiert.Intensivkultur.Reben',
      'humusiert.Intensivkultur.uebrige_Intensivkultur',
      
      # --- premeable surfaces ---
      'vegetationslos.Abbau_Deponie',
      'vegetationslos.Fels',
      'vegetationslos.Geroell_Sand',
      
      # --- waterbodies ---
      'Gewaesser.fliessendes',
      'Gewaesser.Schilfguertel',
      'Gewaesser.stehendes',
      
      # --- buildings) ---
      'Gebaeude',
      
      # --- forests ---
      'bestockt.geschlossener_Wald',
      'bestockt.uebrige_bestockte',
      
      # --- impermeable surfaces ---
      'befestigt.Bahn',
      'befestigt.Flugplatz',
      'befestigt.Strasse_Weg',
      'befestigt.Trottoir',
      'befestigt.uebrige_befestigte',
      'befestigt.Verkehrsinsel',
      'befestigt.Wasserbecken'
    ),
    resistance = c(
      # --- greenspaces ---
      2, 2, 1, 3, 3,
      
      # --- premeable surfaces ---
      3, 3, 2,
      
      # --- waterbodies ---
      3, 1, 1,
      
      # --- buildings) ---
      100,
      
      # --- forests ---
      1,
      2,
      
      # --- impermeable surfaces ---
      10, 100, 10, 6, 6, 10, 3
    )
  )
  
  # Create output raster matching x
  out <- rast(ext(e), nlyrs = 1, vals = NA_real_,
              resolution = res, crs = crs)
  
  # Join resistance values to the vector layer
  lulc_res <- merge(lulc[,field], resistance_table,
                    by.x = field, by.y = "code",
                    all.x = T)
  
  # Warn about unmatched codes
  unmatched <- unique(values(lulc[is.na(lulc_res$resistance), field]))
  if (length(unmatched) > 0) {
    warning("The following LULC codes have no resistance value and will be NA: ",
            paste(unmatched, collapse = ", "))
  }
  
  # Rasterize
  out <- rasterize(lulc_res, out,
                   field = "resistance",
                   fun = max,
                   background = NA,
                   touches = TRUE)
  
  return(out)
}