pcname <- system('uname -n',intern=T)
if (pcname=='crosswood.stanford.edu') {
  Root = "~/Proteomics"
  data.dir = "/srv/gevaertlab/data/Majed"
}else{
  root = "/Users/mmagzoub/Desktop/Proteomics"
  data.dir = "/Volumes/MyDrive/Research"
}

library(TCGAutils)

download_files <- function(cancer) {
  download.27k <- NULL
  download.450k <- NULL
  
  met_lvl_1.dir <- paste0(data.dir, '/GDC_met_lvl_1/', cancer)
  array_designs <- list.dirs(met_lvl_1.dir)
  get_command <- function(dir) {paste0(data.dir, '/executables/gdc-client download -d ', dir,' -m ',dir, '/MANIFEST.txt')}
  
  dir.27k <- paste0(met_lvl_1.dir, '/bulk_download/27K')
  if(file.exists(dir.27k)){
    download.27k <- system(get_command(dir.27k), intern = T)
  }
  dir.450k <- paste0(met_lvl_1.dir, '/bulk_download/450K')
  if(file.exists(dir.450k)){
    download.450k <- system(get_command(dir.450k), intern = T)
  }
  
  list('27K' = download.27k, '450K' = download.450k)
}

map_files <- function(cancer){
  
  per_array_type <- function(array.type){
    files.dir <- paste0(data.dir, '/GDC_met_lvl_1/', cancer, '/bulk_download/', array.type)
    if(file.exists(files.dir)){
      files.paths <- list.files(path = files.dir, pattern = '\\.idat$', recursive = T)
      
      full.paths <- sapply(files.paths, function(path) {paste0(files.dir, '/', path)})
      file.names <- sapply(files.paths, function(path) {substr(path, 38, nchar(path))})
      base.names <- sapply(file.names, function(file.name) {substr(file.name, 1, nchar(file.name)-9)})
      uuids <- sapply(files.paths, function(path) { substr(path, 1, 36)})
      
      files.mapping <- as.data.frame(cbind(full.paths, file.names, base.names))
      rownames(files.mapping) <- uuids
      
      barcodes <- UUIDtoBarcode(id_vector = uuids, id_type = "file_id", legacy = T, end_point = 'center')
      barcodes.parse <- sapply(X = barcodes$cases.samples.portions.analytes.aliquots.submitter_id,
                               FUN = function(barcode){
                                barcode <- unlist(strsplit(barcode, '-')[1])
                                names(barcode) <- c('Project', 'TSS', 'Participant', 'Sample, Vial', 'Portion, Analyte', 'Plate', 'Center')
                                barcode
                            })
      barcodes.parse <- t(as.data.frame(barcodes.parse))
      rownames(barcodes.parse) <- barcodes$file_id
      
      files.mapping <- cbind(barcodes.parse, files.mapping[rownames(barcodes.parse), ])
    } else{
      files.mapping <- NULL
    }
    
    files.mapping
  }
  
  files.map <- list('27K' = per_array_type('27K'), '450K' = per_array_type('450K'))
}

make_batch <- function(batch.name, files.map, array.type){
  files.dir <- paste0(data.dir, '/GDC_met_lvl_1/', cancer, '/by_batch/', array.type)
  
  batch.dir <- paste0(files.dir, '/', batch.name)
  dir.create(batch.dir)
  
  files.batch <- files.map[files.map$Plate == batch.name, ]
  #copy files into folder for batch
  apply(X = files.batch, MARGIN = 1,
        function(file.info){ file.copy(from = as.character(file.info['full.paths']),
                                       to = paste0(batch.dir, '/', file.info['file.names']),
                                       overwrite = T)
        })
  
  files.batch <- files.batch[!duplicated(files.batch$base.names), ]
  samples <- do.call(paste, c(files.batch[,1:5], sep = "-"))
  #this is the slide
  sentrix.id <- sapply(as.character(files.batch$base.names),function(base.name){substr(base.name, start = 1, stop = 10)})
  sentrix.pos <- sapply(as.character(files.batch$base.names),function(base.name){substr(base.name, start = 12, stop = nchar(base.name))})
  sample.group <- sapply(files.batch$`Sample, Vial`,
                         function(sample_vial){
                           sample.code <- as.numeric(substr(sample_vial,1,2))
                           if(sample.code == 1){ 'Tumor' } #code for primary tumor
                           else if(sample.code == 11) {'Normal'} # code for solid tissue normal
                           else if(sample.code == 20) {'Control'} #code for control analyte
                           else { sample.code }
                           })
  
  sample.sheet <- cbind(samples, rep(NA, length(samples)), rep(NA, length(samples)), sample.group,
                        rep(batch.name, length(samples)), rep(NA, length(samples)), rep(NA, length(samples)), rep(NA, length(samples)),
                        rep(NA, length(samples)), sentrix.pos, sentrix.id)
  colnames(sample.sheet) = c('Sample_Name', 'Sample_Well', 'Sample_Plate', 'Sample_Group', 'Pool_ID', 'person', 'age', 'sex', 'status', 'Array', 'Slide')
  
  write.csv(sample.sheet, file = paste0(batch.dir, '/sample_sheet.csv'), row.names = F)
}

org_batches <- function(files.map){
  if(!is.null(files.map$`27K`)){ sapply(unique(files.map$`27K`$Plate), make_batch, files.map$`27K`, '27K') }
  if(!is.null(files.map$`450K`)){ sapply(unique(files.map$`450K`$Plate), make_batch, files.map$`450K`, '450K') }
}

###########

cancer = "BRCA"

download.files <- download_files(cancer)
files.map <- map_files(cancer)
save(files.map, file = paste0(data.dir, '/GDC_met_lvl_1/', cancer, '/bulk_download_map.RData'))
org_batches(files.map)
