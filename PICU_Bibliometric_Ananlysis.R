# Paediatric ward-to-ICU prediction | Reproducible analysis of a fixed export

input_dir <- Sys.getenv("PICU_INPUT", "C:/Users/User/Documents/#$RMA_Medical/R Studio Analysis/InputFiles")
output_dir <- Sys.getenv("PICU_OUTPUT", "C:/Users/User/Documents/#$RMA_Medical/R Studio Analysis/OutputFiles")

run_picu <- function(root, out) {
  if (!dir.exists(root)) stop("Missing InputFiles folder: ",root)
  if (!dir.exists(out) && !dir.create(out,recursive=TRUE)) stop("Cannot create OutputFiles.")
  if (normalizePath(root)==normalizePath(out)) stop("Keep input and output separate.")
  if (!requireNamespace("openxlsx",quietly=TRUE)) {
    lib <- path.expand(strsplit(Sys.getenv("R_LIBS_USER"),.Platform$path.sep,fixed=TRUE)[[1]][1])
    if(is.na(lib)||!nzchar(lib)) stop("Install openxlsx in a writable R library.")
    dir.create(lib,recursive=TRUE,showWarnings=FALSE)
    .libPaths(c(lib,.libPaths()))
    install.packages("openxlsx",lib=lib,repos="https://cloud.r-project.org")
  }
  if(!requireNamespace("openxlsx",quietly=TRUE))stop("The Excel export requires openxlsx.")
  work <- tempfile("picu_")
  stopifnot(dir.create(work))
  on.exit(unlink(work,recursive=TRUE),add=TRUE)
  path <- function(x) file.path(work,paste0("PICU_",x))
  tables <- list()
  emit <- function(x,k) tables[[k]] <<- x
  # Input checks
  readcsv <- function(f) read.csv(f,check.names=FALSE,colClasses="character",
    na.strings=NULL,fileEncoding="UTF-8-BOM",comment.char="",fill=FALSE)
  files <- file.path(root,c("PubMed-csv-ChildMeSHT-set.csv","pubmed-ChildMeSHT-set.nbib",
    "OpenAlex-works-2026-12-30T11-25-26.csv","OpenAlex-works-2026-12-30T08-20-38.ris",
    "Cochrane-citation-export.csv","Cochrane_citation-export.ris",
    "PubMed-abstract-ChildMeSHT-set.txt","Search Strings.txt"))
  if(any(!file.exists(files))) stop("Missing files: ",paste(basename(files[!file.exists(files)]),collapse=", "))
  # Protect record-level annotations against reordered or replaced input data.
  expected <- c("abc680b798bf141f5d3671dbb2d81dd5",
    "062e9c6bbfad44421232b9a46b04b9c1",
    "caf15fc3a471bd8aaa69ab26600febee",
    "f861f292c2c46149ab35ff1fbaf83381",
    "2b676bcccc6f468ab0c8e57449968e18",
    "7605e8741a4a10c04d8a1b763d2b14bb",
    "ab9f969a073c28419f9013187f20ea62",
    "ffaf4628ae7367fa4b4e0325c9fba243")
  if (!identical(unname(tools::md5sum(files)),expected))
    stop("These annotations require the original eight exports. Input files have changed.")
  emit(data.frame(File=basename(files),MD5=expected),"Input_checks")
  queries <- readLines(files[8],warn=FALSE,encoding="UTF-8")
  clean <- function(x) trimws(gsub("[[:space:]]+"," ",x))
  norm <- function(x) gsub("[^a-z0-9]","",tolower(gsub("&amp;"," and ",x,fixed=TRUE)))
  doi <- function(x) sub("^(https?://(dx\\.)?doi\\.org/|doi: *)","",tolower(trimws(x)))
  join <- function(x) paste(unique(trimws(x[!is.na(x)&nzchar(trimws(x))])),collapse="; ")
  parts <- function(x) {v<-trimws(unlist(strsplit(x,";",fixed=TRUE)));unique(v[nzchar(v)])}
  parse_tags <- function(f,nb=FALSE) {
    v<-readLines(f,encoding="UTF-8",warn=FALSE)
    starts<-which(grepl(if(nb) "^PMID-" else "^TY  -",v))
    if(!nb && sum(grepl("^ER  -",v))!=length(starts)) stop("Incomplete RIS")
    lapply(seq_along(starts),function(i){
      z<-v[starts[i]:(c(starts,length(v)+1)[i+1]-1)]
      if(!nb) z<-z[seq_len(which(grepl("^ER  -",z))[1])]
      z<-z[nzchar(trimws(z))]
      tag<-grepl("^[A-Z0-9]{2,4} *- ",z)
      if(nb) {
        z<-vapply(split(z,cumsum(tag)),paste,collapse=" ",FUN.VALUE="")
      } else z<-z[tag]
      split(clean(sub("^[A-Z0-9]{2,4} *- *","",z)),trimws(substr(z,1,4)))
    })
  }
  field<-function(z,k) vapply(z,function(r) join(r[[k]]),"",USE.NAMES=FALSE)
  p<-readcsv(files[1]); n<-parse_tags(files[2],TRUE)
  o<-readcsv(files[3]); a<-parse_tags(files[4])
  h<-readcsv(files[5]); b<-parse_tags(files[6])
  align<-function(k,y){
    if(anyDuplicated(k)||anyDuplicated(y)||!setequal(k,y)) stop("CSV and tagged records differ. Check IDs.")
    match(k,y)
  }
  n<-n[align(p$PMID,field(n,"PMID"))]
  a<-a[align(norm(o$Title),norm(field(a,"TI")))]
  b<-b[align(h[["CENTRAL ID"]],field(b,"AN"))]
  txt<-grep("^PMID: ",readLines(files[7],warn=FALSE),value=TRUE)
  stopifnot(setequal(p$PMID,sub("^PMID: ([0-9]+).*","\\1",txt)))
  make<-function(src,id,title,yr,au,j,di,pm,ab,kw,mesh,ad,type,oa="",indexed=""){
    data.frame(Source=src,SourceID=id,Title=clean(title),Year=yr,Authors=au,Journal=j,
      DOI=doi(di),PMID=pm,Abstract=clean(ab),AuthorKeywords=kw,MeSH=mesh,
      Affiliation=ad,Type=type,OA_terms=oa,CENTRAL_terms=indexed)
  }
  au<-field(n,"FAU"); au[au==""]<-field(n,"AU")[au==""]
  raw<-rbind(
    make("PubMed",p$PMID,p$Title,p[["Publication Year"]],au,field(n,"JT"),p$DOI,p$PMID,
         field(n,"AB"),field(n,"OT"),field(n,"MH"),field(n,"AD"),field(n,"PT")),
    make("OpenAlex",sprintf("OArow%03d",seq_len(nrow(o))),o$Title,o$Year,field(a,"AU"),
         field(a,"T2"),field(a,"DO"),"",o$Abstract,"","",field(a,"C1"),"",field(a,"KW")),
    make("CENTRAL",h[["CENTRAL ID"]],h$Title,h$Year,field(b,"AU"),h$Source,h$DOI,
         gsub("[^0-9]","",h[["PubMed ID"]]),h$Abstract,"","","",h[["Publication Type"]],"",h$Keywords))
  # Source IDs for OpenAlex are local row labels. Retain unmatched metadata separately.
  key<-ifelse(raw$DOI!="",paste0("doi:",raw$DOI),paste0("row:",seq_len(nrow(raw))))
  raw$ID<-sprintf("P%04d",match(key,unique(key)))
  groups<-split(seq_len(nrow(raw)),raw$ID)
  dup<-raw[duplicated(key)|duplicated(key,fromLast=TRUE),c("ID","Source","SourceID","DOI","Title","Year")]
  emit(dup,"Duplicate_groups")
  d<-do.call(rbind,lapply(groups,function(ix){
    y<-raw[ix,,drop=FALSE]; z<-y[1,,drop=FALSE]
    if(length(unique(norm(y$Title)))>1) stop("Review DOI conflict ",z$ID)
    for(k in names(z)) if(z[[k]]=="") z[[k]]<-join(y[[k]])
    for(k in c("Source","SourceID","Type")) z[[k]]<-join(y[[k]])
    z$Abstract<-y$Abstract[which.max(nchar(y$Abstract))]
    z
  }))
  rownames(d)<-NULL
  # Suggest near matches only. No fuzzy pair is automatically deleted.
  titles<-norm(d$Title); pairs<-list()
  for(i in seq_along(titles)){
    j<-which(seq_along(titles)>i & abs(nchar(titles)-nchar(titles[i]))<=0.10*pmax(nchar(titles),nchar(titles[i])))
    if(!length(j)) next
    s<-1-as.numeric(adist(titles[i],titles[j]))/pmax(1,nchar(titles[i]),nchar(titles[j]))
    for(k in which(s>=.90)) pairs[[length(pairs)+1]]<-data.frame(ID1=d$ID[i],ID2=d$ID[j[k]],
      Similarity=round(s[k],4),Title1=d$Title[i],Title2=d$Title[j[k]])
  }
  emit(if(length(pairs)) do.call(rbind,pairs) else data.frame(ID1=character(),ID2=character()),"Possible_duplicates")
  counts<-function(x) data.frame(Source=unique(x$Source)[1],Records=nrow(x),DOI=sum(x$DOI!=""),Abstract=sum(x$Abstract!=""))
  quality<-do.call(rbind,lapply(split(raw,raw$Source),counts))
  emit(rbind(quality,transform(counts(d),Source="After DOI merge")),"Coverage")
  stopifnot(!anyDuplicated(d$PMID[nzchar(d$PMID)]), !anyDuplicated(d$DOI[nzchar(d$DOI)]))
  esc<-function(x) gsub(">","&gt;",gsub("<","&lt;",gsub("&","&amp;",x,fixed=TRUE),fixed=TRUE),fixed=TRUE)
  # PCC screening. The second pass codes only this fixed export.
  corpus <- tolower(paste(d$Title, d$Abstract))
  has <- function(pattern, x = corpus) grepl(pattern, x, perl = TRUE, ignore.case = TRUE)
  child <- has("pa?ediatr|child|adolesc|youth|infant|\\bpicu\\b")
  ward <- has("ward|inpatient|hospitali[sz]ed|from the floor|non-icu|routine to icu")
  ml <- has("machine[- ]learning|deep[- ]learning|neural network|random forest|boosting|xgboost|lightgbm|support vector|regulari[sz]ed logistic|pcart|pdews|lasso")
  prediction <- has("predict|early.warning|risk stratifi")
  unit <- "(?:\\b[pmn]?icu\\b|intensive care|critical care)"
  transfer <- has(paste0("transfer.{0,70}", unit, "|", unit, ".{0,45}transfer"))
  event <- paste0("(?:unplanned|unexpected|unscheduled|emergent|urgent|nonelective|non-elective) ",
                  "(?:[^.;]{0,65}", unit, "[^.;]{0,18}transfer|[^.;]{0,20}transfer[^.;]{0,50}", unit, ")")
  explicit <- has(event)
  reason <- rep("", nrow(d))
  reject <- function(mask, label) reason[mask & reason == ""] <<- label
  reject(has("trial registry|trial register|clinicaltrials.gov", paste(d$Journal,d$Type)), "Registry")
  reject(has("readmission",d$Title), "Readmission")
  reject(has("systematic review|meta-analysis|scoping review|umbrella review|bibliometric|protocol for|study protocol|editorial|preprint",paste(d$Title,d$Type)), "Secondary, protocol or preliminary publication")
  reject(!nzchar(d$Abstract), "Insufficient metadata")
  reject(!child, "Paediatric population not identified")
  reject(!transfer, "ICU transfer not identified")
  reject(!ward, "Ward context unclear")
  reject(has("0[- ]24 years|picu/nicu|adult and p[ae]+diatric"), "Mixed population")
  reject(!ml, "ML not identified")
  reject(!prediction | !has("develop|train|validat|evaluat|performance|retrospective|cohort"), "Prediction study unclear")
  reject(!explicit, "Unplanned status unclear")
  reject(has("nurse-led digital early warning",d$Title), "Programme outcome")
  z <- d[c("ID","Title","Year","DOI","PMID","Source","Type")]
  z$FirstPass <- ifelse(reason=="","Candidate",reason)
  z$Decision <- ifelse(reason=="","Core","Exclude")
  z$Reason <- ifelse(reason=="","Explicit unplanned transfer signal",reason)
  z$Algorithm <- z$Validation <- z$Endpoint <- z$Horizon <- z$Notes <- ""
  z$OriginalFlag <- FALSE
  classify <- function(ids, decision, note) {
    ix <- match(sprintf("P%04d",ids),z$ID)
    stopifnot(!anyNA(ix), !any(z$Decision[ix]=="Core"))
    z$Decision[ix] <<- decision
    z$Reason[ix] <<- note
  }
  # Ambiguous published outcomes remain outside the primary set.
  classify(c(7,12,15), "Sensitivity", "Ward transfer predicted. Planned transfers not explicitly ruled out.")
  classify(13, "Sensitivity", "pCART implementation. Transfer is the model target, critical events the impact outcome.")
  classify(85, "Sensitivity", "Burn cohort with PICU transfer prediction. Verify ward origin and transfer intent.")
  classify(107, "Sensitivity", "Ward model with ICU transfer as secondary outcome. Check age and transfer intent.")
  # Evidence update. All IDs are bound to the ordered source files by checksum.
  classify(6, "Core", "Published Methods include unplanned PICU admission in the RAPID deterioration composite.")
  classify(24, "Exclude", "Early ICU admission within 24 hours. A ward-only unplanned endpoint is not established.")
  classify(102, "Exclude", "Actual transfer within 48 hours of admission. Unplanned status not established in available outcome definition.")
  classify(32, "Exclude", "Paediatric analysis is available. Transfer intent is not specified in the evidence used.")
  classify(39, "Exclude", "Early PICU transfer model uses logistic regression. No explicit unplanned endpoint established.")
  classify(48, "Exclude", "Transfer within 14 days of febrile neutropenia. Evidence does not establish an unplanned ward endpoint.")
  classify(61, "Exclude", "Inpatient deterioration model. Available abstract does not establish unplanned ICU transfer as an outcome component.")
  classify(73, "Exclude", "Predicts routine versus ICU care location, including direct admission, not a distinct unplanned transfer target.")
  classify(91, "Exclude", "Assesses future care location and prediction errors. Unplanned transfer is not separately established.")
  classify(82, "Exclude", "Unplanned transfer is explicit. The reported cohort spans ages 0-24 with combined PICU/NICU outcome. Separate child results not established.")
  classify(120, "Exclude", "Transfer is mentioned as clinical context. The available deterioration definition does not establish an unplanned ICU target.")
  classify(121, "Exclude", "Pediatrics meeting abstract, issue 1_MeetingAbstract, pages 11-12.")
  classify(123, "Exclude", "Numbered conference abstract 705, Critical Care Medicine, S325 only.")
  classify(124, "Exclude", "Numbered conference report 1351, Critical Care Medicine issue 3S. Full original article not established.")
  classify(136, "Exclude", "Numbered meeting report 1133, Critical Care Medicine page 564 only.")
  classify(127, "Exclude", "AMIA record lacks an abstract and DOI in this export. Neither full paper nor unplanned target established. Not merged with P0039.")
  classify(134, "Exclude", "Conference abstract 48, Supplement 1, page S39. Not assumed identical to P0085.")
  classify(c(59,62,72,125,132,141,180,264,270,353,398), "Exclude", "Different outcome, care setting or population in title")
  classify(c(69,83,88,126,130,133,135,137,138,139,142,143), "Exclude", "No original ward transfer prediction identified in available metadata")
  # Extra cases missed by the initial uncertainty filter
  classify(42, "Exclude", "DIT combines death, intubation and any ICU transfer. Logistic regression predicts DIT and clustering is exploratory.")
  classify(128, "Exclude", "Unplanned transfer is a programme safety outcome, not an established prediction target of the model.")
  classify(38, "Exclude", "Conventional multivariable logistic score only")
  classify(37, "Exclude", "Perioperative morbidity model outside ward prediction scope")
  classify(45, "Exclude", "Target is an alarm-triggered intervention")
  classify(5, "Exclude", "Critical event definition excludes transfer")
  classify(64, "Exclude", "Referral to tertiary care or respiratory support")
  original_flags <- c("P0006",
    "P0007",
    "P0012",
    "P0013",
    "P0015",
    "P0024",
    "P0032",
    "P0039",
    "P0048",
    "P0059",
    "P0061",
    "P0062",
    "P0069",
    "P0072",
    "P0073",
    "P0082",
    "P0083",
    "P0085",
    "P0088",
    "P0091",
    "P0102",
    "P0107",
    "P0120",
    "P0121",
    "P0123",
    "P0124",
    "P0125",
    "P0126",
    "P0127",
    "P0130",
    "P0132",
    "P0133",
    "P0134",
    "P0135",
    "P0136",
    "P0137",
    "P0138",
    "P0139",
    "P0141",
    "P0142",
    "P0143",
    "P0180",
    "P0264",
    "P0270",
    "P0353",
    "P0398")
  annotations <- data.frame(
    DOI = c("10.1016/j.bj.2021.01.003",
    "10.4266/acc.2022.00976",
    "10.2196/medinform.8680",
    "10.3233/shti220160",
    "10.1542/hpeds.2023-007308",
    "10.1038/s41598-024-55528-1"),
    Algorithm = c("Deep learning",
    "Deep learning",
    "Neural network; Regularised logistic regression",
    "XGBoost",
    "LightGBM; Random forest",
    "Deep learning"),
    Validation = c("Temporal",
    "Multicentre",
    "Temporal",
    "Nested cross-validation",
    "Internal; Temporal",
    "Internal holdout"),
    Endpoint = c("Direct",
    "Direct",
    "Direct",
    "Qualified transfer",
    "Composite",
    "Composite"),
    Horizon = c("",
    "24 h",
    "1-16 h",
    "",
    "24 h",
    ""),
    Notes = c("pDEWS predicts unexpected transfer and arrest separately.",
    "Unexpected ward transfer evaluated separately from cardiac arrest in Figure 5B.",
    "Five criteria for suspected unplanned transfer.",
    "Title specifies unplanned transfer with critical deterioration.",
    "Transfer within 24 h or mortality within 48 h. ICU admissions from emergency and operating rooms excluded by Methods.",
    "Resuscitation, unplanned ICU transfer or death."))
  annotations <- rbind(annotations,data.frame(DOI="10.1038/s41598-020-67835-4",
    Algorithm="RAPID index", Validation="Clinical evaluation", Endpoint="Composite", Horizon="",
    Notes="The reference standard includes unplanned PICU admission and other ward emergencies. See Methods, PMC7347866."))
  idx <- match(annotations$DOI, z$DOI)
  stopifnot(setequal(idx,which(z$Decision=="Core")))
  z[idx,names(annotations)[-1]] <- annotations[-1]
  z$OriginalFlag <- z$ID %in% original_flags
  z$Paediatric <- child
  z$Inpatient <- ward
  z$ML <- ml
  z$Prediction <- prediction
  z$Transfer <- transfer
  z$ExplicitEvent <- explicit
  z$AbstractPresent <- nzchar(d$Abstract)
  z$Abstract <- d$Abstract
  cases <- sprintf("P%04d",c(6,24,102,32,39,48,61,73,91,82,120,121,123,124,136,127,134,42,128))
  z$PrimaryDecision <- ifelse(z$Decision=="Core","Include","Exclude")
  z$Basis <- ifelse(z$AbstractPresent,"Title and abstract metadata","Export metadata only")
  z$Link <- ifelse(nzchar(z$DOI),paste0("https://doi.org/",z$DOI),ifelse(nzchar(z$PMID),
    paste0("https://pubmed.ncbi.nlm.nih.gov/",z$PMID,"/"),"See original export"))
  z$Basis[z$ID=="P0006"] <- "RAPID published Methods and abstract"
  z$Link[z$ID=="P0006"] <- "https://pmc.ncbi.nlm.nih.gov/articles/PMC7347866/"
  conf <- z$ID %in% sprintf("P%04d",c(121,123,124,136,134))
  z$Basis[conf] <- "Conference metadata and Crossref issue or pages"
  z$Link[conf] <- paste0("https://api.crossref.org/works/",z$DOI[conf])
  # Publication-level evidence. Separate target reporting from composite outcomes.
  ix <- match(sprintf("P%04d", c(6,21,28,30,34,43,51)), z$ID)
  stopifnot(setequal(ix,which(z$Decision=="Core")))
  z$Basis[ix] <- c("Methods, clinical deterioration reference standard",
    "PubMed abstract, transfer-specific results", "Published Figure 5B, unexpected transfer",
    "PubMed Methods, five criteria for suspected unplanned transfer",
    "Title and abstract, medical and surgical wards",
    "Published Methods, outcome and excluded admission routes",
    "PubMed abstract, critical event definition")
  z$Link[ix] <- paste0("https://pubmed.ncbi.nlm.nih.gov/",z$PMID[ix],"/")
  z$Link[ix[c(1,3,6)]] <- c("https://www.nature.com/articles/s41598-020-67835-4",
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC9732200/",
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC11293885/")
  z$Reason[ix] <- z$Notes[ix]
  z$Basis[z$ID=="P0007"] <- "Published Methods, direct ward to ICU transfer"
  z$Link[z$ID=="P0007"] <- "https://pmc.ncbi.nlm.nih.gov/articles/PMC9262766/"
  emit(z[ix,c("ID","Title","DOI","Endpoint","Reason","Basis","Link")],"Outcome_evidence")
  emit(data.frame(Record=c("P0243 and P0244","P0082","P0007","P0028"),
    Finding=c("Similar titles but different DOIs and reports of neonatal hypoglycaemia. Neither enters the analysis.",
    "F-WIN includes ages 0-24 and a combined PICU/NICU outcome. Separate scenario below.",
    "Direct transfer does not by itself establish unplanned status.",
    "Transfer is reported separately in Figure 5B. Previous multiple-event coding revised.")),"Decision_notes")
  cols <- c("ID","PrimaryDecision","Reason","Basis","Link","Title","DOI")
  changes <- z[match(cases,z$ID),cols]
  stopifnot(!anyNA(changes$ID),sum(changes$PrimaryDecision=="Include")==1)
  emit(changes,"Evidence_19")
  emit(z[z$Decision!="Exclude"|z$ID %in% cases,c(cols,"Endpoint","Notes")],"Eligibility_checks")
  emit(data.frame(Topic=c("Scope","Outcome","Method","Reports","Uncertainty","Sensitivity","Timing"),
    Rule=c("Hospitalised children on wards. Separate paediatric results required in mixed cohorts. P0043 excludes emergency and operating room routes.",
    "Unexpected ICU transfer as a direct, qualified, multiple or composite outcome. Direct-only subset reported separately.",
    "Prediction using machine learning. Conventional logistic regression alone is insufficient.",
    "Original research articles. Omit meeting abstracts, protocols, secondary reports and registrations.",
    "Exclude from main set when eligibility cannot be established. This can miss eligible research.",
    "Six borderline studies added for a broader descriptive count only. This is a judgement-based subset.",
    "Post hoc rules and AI-assisted amendments applied to fixed records. No independent full-text review.")),"Selection_rules")
  emit(z[z$OriginalFlag,c("ID","FirstPass","Decision","Reason","Title")],"Reassessment")
  counts <- table(factor(z$Decision,levels=c("Core","Sensitivity","Exclude")))
  stopifnot(sum(counts)==nrow(d),all(nzchar(z$Reason)),!anyDuplicated(z$ID))
  flow <- data.frame(Stage=c("Retrieved","Repeated DOI","Screened","Included","Excluded"),
                     N=c(nrow(raw),nrow(raw)-nrow(d),nrow(d),counts[1],sum(counts[2:3])))
  emit(flow,"Flow")
  print(flow,row.names=FALSE)
  # Controlled labels
  map_labels <- function(x,kind,fun,split_items=TRUE){
    cells <- if(split_items)lapply(x,parts) else lapply(x,function(v)v[nzchar(v)])
    original <- sort(unique(unlist(cells)))
    if(!length(original)) return(x)
    mapping <- data.frame(Original=original,Standard=fun(original))
    emit(mapping[mapping$Original!=mapping$Standard,,drop=FALSE],paste0(kind,"_changes"))
    vapply(cells,function(v)join(mapping$Standard[match(v,mapping$Original)]),"")
  }
  d$TruncatedAuthors <- grepl("(^|; *)et al[.]?($|;)",d$Authors,ignore.case=TRUE)
  d$Authors <- map_labels(d$Authors,"Authors",function(v){
    v <- clean(v)
    v[grepl("^(et al[.]?|anonymous|n/a|unknown)$",v,ignore.case=TRUE)] <- ""
    v
  })
  d$Journal <- map_labels(d$Journal,"Sources",function(v){
    v <- clean(v)
    v[grepl("^pediatric critical care medicine *(:|$)",v,ignore.case=TRUE)] <- "Pediatric Critical Care Medicine"
    v[tolower(v)=="critical care medicine"] <- "Critical Care Medicine"
    v[tolower(v)=="plos one"] <- "PLOS ONE"
    v[match(tolower(v),tolower(v))]
  },FALSE)
  d$AuthorKeywords <- map_labels(d$AuthorKeywords,"Keywords",function(v){
    v <- gsub("paediatric","pediatric",tolower(clean(v)),fixed=TRUE)
    v <- gsub("machine-learning","machine learning",v,fixed=TRUE)
    gsub("modelling","modeling",v,fixed=TRUE)
  })
  journal_names <- c("Scientific Reports","Biomedical Journal","Acute and Critical Care",
    "JMIR Medical Informatics","Studies in Health Technology and Informatics","Hospital Pediatrics")
  ji <- match(tolower(d$Journal),tolower(journal_names))
  d$Journal[!is.na(ji)] <- journal_names[ji[!is.na(ji)]]
  authors <- sort(unique(unlist(lapply(d$Authors,parts))))
  keys <- tolower(sub("^([^,]+), *(.).*","\\1, \\2",authors))
  flag <- duplicated(keys) | duplicated(keys,fromLast=TRUE)
  emit(data.frame(ReviewKey=keys[flag],Author=authors[flag]),"Review_name_variants" )
  keep <- z$Decision=="Core"
  f <- cbind(d[keep,],z[keep,c("Algorithm","Validation","Endpoint","Horizon","Notes")])
  emit(flow,"Flow")

  emit(as.data.frame(table(Group=z$Decision,Reason=z$Reason),responseName="Count") |>
         subset(Count>0),"Screening_reasons")
  # Fixed OpenAlex DOI matches. Geography uses the original affiliation labels.
  snapshot <- data.frame(
    DOI = c("10.1016/j.bj.2021.01.003",
    "10.4266/acc.2022.00976",
    "10.2196/medinform.8680",
    "10.3233/shti220160",
    "10.1542/hpeds.2023-007308",
    "10.1038/s41598-024-55528-1"),
    WorkID = c("https://openalex.org/W3121817012",
    "https://openalex.org/W4310084008",
    "https://openalex.org/W2770222727",
    "https://openalex.org/W4281762558",
    "https://openalex.org/W4389393459",
    "https://openalex.org/W4392196538"),
    Retrieved = c("2026-12-31",
    "2026-12-31",
    "2026-12-31",
    "2026-12-31",
    "2026-12-31",
    "2026-12-31"),
    OAUpdated = c("2026-12-29T07:05:21.630693",
    "2026-12-19T07:32:56.254426",
    "2026-12-23T07:11:59.697180",
    "2026-12-07T08:38:52.554165",
    "2026-12-29T07:05:21.630693",
    "2026-12-29T07:05:21.630693"),
    Citations = c(39,
    21,
    98,
    11,
    21,
    7),
    Refs = c("W1522301498; W1576808520; W162522237; W1921733975; W1966716734; W1993450187; W1999764447; W2011642287; W2012769365; W2042745911; W2049522634; W2053328848; W2057773130; W2064675550; W2088288886; W2095705004; W2100395192; W2101134120; W2101199071; W2103645914; W2104135620; W2107141393; W2114292330; W2138673614; W2149135181; W2150945510; W2154039449; W2159925395; W2164590511; W2166017842; W2318960778; W2333797204; W2337276162; W2342293764; W2345073978; W2464614383; W2546652315; W2569514612; W2595524454; W2896970610; W2900381143; W2919115771; W2937030683; W2945543078; W2963430600; W2968923792; W2969764388; W3001468446; W3031884707; W6982273903",
    "W1522301498; W162522237; W1980694603; W2012769365; W2053328848; W2064675550; W2095705004; W2103645914; W2114292330; W2154039449; W2416677955; W2546652315; W2595524454; W2598949110; W2611522459; W2736387358; W2743451665; W2803046458; W2811095531; W2900344435; W2910209187; W2942762378; W2963430600; W2964121744; W2969764388; W3006176871; W3008695158; W3009583110; W3011770729; W3013027548; W3013411683; W3013776757; W3121817012; W3127519692; W3128049448; W3157120230; W4231930751; W4255421341",
    "W139044672; W1850325679; W1898928487; W1921733975; W1961125951; W1982685794; W1996796871; W1999907667; W2000658385; W2002514548; W2004290125; W2004915807; W2010657328; W2011642287; W2012048170; W2012769365; W2038981426; W2047944129; W2053328848; W2091825929; W2095705004; W2096758262; W2101134120; W2114717670; W2128962082; W2138673614; W2146089916; W2150945510; W2160512933; W2161015626; W2161299495; W2171826252; W2265226819; W2280404143; W2295559204; W2323525554; W2333797204; W2604972438; W2919115771; W788217788",
    "W1564216399; W2012769365; W2019694480; W2034175246; W2049619602; W2053328848; W2057773130; W2127534241; W2154776925; W2482405062; W2595524454; W2770222727; W2900344435; W2953469047; W2968723626; W3001777144; W3032223628; W3034146217; W3121817012; W3131760363; W3168380272; W3194154461",
    "W1530010062; W1888621540; W1994682257; W1994763846; W2011642287; W2022914868; W2049619602; W2053328848; W2057773130; W2080160302; W2101234009; W2127534241; W2150945510; W2155982020; W2163869108; W2169716101; W2242131369; W2275544563; W2337276162; W2546652315; W2555667994; W2736387358; W2770222727; W2793577799; W2802264455; W2803660715; W2895072154; W2959986747; W2997591727; W3015460073; W3034146217; W3154476690; W3216992405; W4210840326; W4224243744; W4224859697; W4280610377; W4324020251",
    "W1479760694; W1496432812; W1972790519; W2011642287; W2053328848; W2074566427; W2085142063; W2096758262; W2101234009; W2107406434; W2116627890; W2142203142; W2157083748; W2163869108; W2169716101; W2546652315; W2556434513; W2595524454; W2598949110; W2749772809; W2942762378; W2970971581; W3022298391; W3107261906; W3121817012; W3187200445; W4212766976; W4302287503; W4315641428"),
    Countries = c("KR",
    "KR",
    "US",
    "US",
    "US",
    "KR"),
    Institutions = c("Asan Medical Center; University of Ulsan; VUNO",
    "Asan Medical Center; University of Ulsan; VUNO; Seoul National University; Severance Children's Hospital; Yonsei University; Kyungpook National University; Pusan National University; Samsung Medical Center; Sungkyunkwan University",
    "MITRE Corporation; Cincinnati Children's Hospital; Children's National Health System; Boston Children's Hospital",
    "Children's Hospital of Philadelphia; University of Pennsylvania",
    "Duke University; Weill Cornell Medical Center; Mayo Clinic",
    "Seoul National University; National Medical Center"))
  rapid <- match("10.1038/s41598-020-67835-4",doi(field(a,"DO")))
  stopifnot(!is.na(rapid))
  snapshot <- rbind(snapshot,data.frame(DOI="10.1038/s41598-020-67835-4",
    WorkID="",Retrieved="2026-12-30",OAUpdated="",Citations=as.numeric(o[["Citation count"]][rapid]),
    Refs="",Countries="GB",Institutions="Birmingham Children's Hospital; Aston University; University of Birmingham"))
  m <- match(f$DOI,snapshot$DOI)
  stopifnot(!anyNA(m),!anyDuplicated(snapshot$WorkID))
  f <- cbind(f,snapshot[m,-1])
  f$ExportCitations <- as.numeric(o[["Citation count"]][match(f$ID,raw$ID[raw$Source=="OpenAlex"])])
  crossref <- c(
    "10.1038/s41598-020-67835-4" = "10.1001/archinternmed.2009.424; 10.1002/jhm.2026; 10.1002/sim.2677; 10.1007/978-3-540-48713-5_24; 10.1007/s10877-018-0198-0; 10.1007/s10916-018-0943-4; 10.1016/j.ijmedinf.2017.12.018; 10.1016/j.jcrc.2006.06.007; 10.1016/j.resuscitation.2016.02.005; 10.1016/j.resuscitation.2016.07.230; 10.1093/intqhc/mzx149; 10.1097/01.ccm.0000235743.38172.6e; 10.1097/ccm.0000000000000340; 10.1097/ccm.0b013e3181fb7b1c; 10.1109/bsn.2012.31; 10.1109/ichi.2017.88; 10.1109/mc.2013.157; 10.1109/tsmcc.2009.2032660; 10.1111/ijcp.12846; 10.1111/jan.12959; 10.1111/jpc.12019; 10.1126/science.aau0780; 10.1136/bmjopen-2014-006606; 10.1136/bmjopen-2016-014497; 10.1136/bmjopen-2017-020162; 10.1136/bmjpo-2017-000241; 10.1136/bmjqs-2011-000692; 10.1136/bmjqs-2012-001747; 10.1145/1098918.1098979; 10.1186/1472-6947-13-28; 10.1186/1742-4682-8-40; 10.1186/cc7998; 10.1186/cc9208; 10.1186/s40814-019-0415-8; 10.13026/v64v-d857; 10.1586/17434440.2015.1050957; 10.2196/10041; 10.2196/jmir.8775; 10.2196/medinform.5186; 10.7189/jogh.08.020303",
    "10.1016/j.bj.2021.01.003" = "10.1002/cncr.32436; 10.1007/978-1-4471-0123-9_3; 10.1007/s00431-018-3285-9; 10.1007/s40746-014-0005-1; 10.1007/s40844-019-00157-x; 10.1016/j.comnet.2016.12.019; 10.1016/j.iccn.2005.09.003; 10.1016/j.jbi.2013.06.011; 10.1016/j.jclinepi.2015.02.010; 10.1016/j.jcrc.2006.06.007; 10.1016/j.jemermed.2016.02.026; 10.1016/j.jtcvs.2016.03.083; 10.1016/j.pedn.2016.10.005; 10.1016/j.resuscitation.2014.04.009; 10.1016/j.resuscitation.2019.04.007; 10.1038/nature14539; 10.1038/s41524-019-0221-0; 10.1056/nejmra0910926; 10.1097/01.ccm.0000119428.02968.9e; 10.1097/01.pcc.0000262947.72442.ea; 10.1097/ccm.0000000000001738; 10.1097/ccm.0000000000003803; 10.1097/ccm.0000000000003912; 10.1097/ccm.0b013e3181fb7b1c; 10.1097/ccm.0b013e31825feb3f; 10.1097/pcc.0000000000000444; 10.1097/pcc.0b013e318198b02c; 10.1136/adc.2004.069401; 10.1136/bmjopen-2016-014497; 10.1136/emj.2007.054965; 10.1162/neco.1997.9.8.1735; 10.1177/0009922811430342; 10.1186/s13054-015-0999-1; 10.1186/s13054-020-02962-y; 10.1371/journal.pone.0072534; 10.1371/journal.pone.0118432; 10.1542/hpeds.2013-0062; 10.1542/peds.2009-0338; 10.1542/peds.2010-0756; 10.1542/peds.2011-0227; 10.1542/peds.2014-0140; 10.18773/austprescr.2003.082; 10.21037/tp.2018.09.12; 10.4028/www.scientific.net/jera.24.124; 10.7326/m13-1522",
    "10.4266/acc.2022.00976" = "10.1002/cncr.32436; 10.1016/j.bj.2021.01.003; 10.1016/j.ijmedinf.2018.01.001; 10.1016/j.jclinepi.2015.02.010; 10.1016/j.pedn.2016.10.005; 10.1016/j.resuscitation.2014.04.009; 10.1016/j.resuscitation.2021.04.013; 10.1016/j.tig.2020.03.005; 10.1016/s2213-2600(18)30425-9; 10.1038/s41591-020-0789-4; 10.1097/ccm.0000000000004236; 10.1097/mej.0000000000000493; 10.1097/pq9.0000000000000271; 10.1097/pq9.0000000000000274; 10.1097/pq9.0000000000000278; 10.1136/archdischild-2016-311088; 10.1136/archdischild-2018-314807; 10.1136/bmjopen-2016-014497; 10.1136/bmjopen-2018-022105; 10.1161/jaha.118.008678; 10.1162/neco.1997.9.8.1735; 10.1164/rccm.202007-2700oc; 10.1186/s12887-018-1099-6; 10.1186/s13049-020-0713-4; 10.1542/peds.2010-0756; 10.1542/peds.2014-0140; 10.2196/25991; 10.2345/0899-8205-46.4.268; 10.3389/fped.2018.00410; 10.48550/arxiv.1412.6980; 10.7326/m13-1522",
    "10.2196/medinform.8680" = "10.1001/archinternmed.2009.424; 10.1001/jama.2016.0287; 10.1001/jama.295.1.50; 10.1002/jhm.2132; 10.1007/bf01709751; 10.1007/s11704-015-4478-2; 10.1016/j.jbi.2009.08.007; 10.1016/j.jbi.2013.06.011; 10.1016/j.jcrc.2006.06.007; 10.1016/j.resuscitation.2004.05.016; 10.1016/j.resuscitation.2014.04.009; 10.1038/nature14539; 10.1080/01621459.1999.10474144; 10.1093/jamia/ocu051; 10.1097/01.pcc.0000262947.72442.ea; 10.1097/ccm.0000000000001571; 10.1097/pcc.0000000000000444; 10.1109/jproc.2015.2501978; 10.1109/tnn.2011.2160459; 10.1136/bmjopen-2012-000849; 10.1136/jamia.2009.001560; 10.1145/1015330.1015332; 10.1145/1015330.1015435; 10.1145/2783258.2788613; 10.1145/502512.502529; 10.1177/0194599810393441; 10.1186/1471-2105-12-412; 10.1186/s13054-015-0999-1; 10.1186/s13755-016-0015-4; 10.1371/journal.pone.0174708; 10.1377/hlthaff.2012.0693; 10.1378/chest.98.6.1388; 10.1542/peds.2009-0338; 10.1542/peds.2014-0140; 10.2196/medinform.3445; 10.2196/medinform.3447; 10.3102/10769986018002155; 10.5694/j.1326-5377.1999.tb123492.x",
    "10.3233/shti220160" = "",
    "10.1542/hpeds.2023-007308" = "10.1001/jama.2018.0948; 10.1001/jamapediatrics.2013.3266; 10.1002/(sici)1097-0258(20000515)19:9<1141::aid-sim479>3.0.co;2-f; 10.1002/jhm.2042; 10.1002/jhm.971; 10.1016/j.chest.2022.02.001; 10.1016/j.ijmedinf.2018.01.001; 10.1016/j.ijmedinf.2021.104466; 10.1016/j.jcrc.2006.06.007; 10.1016/j.jtcvs.2016.03.083; 10.1016/j.jtcvs.2021.10.060; 10.1016/j.pedn.2012.12.002; 10.1016/j.pedn.2016.10.005; 10.1016/j.resuscitation.2014.04.009; 10.1016/j.resuscitation.2016.02.005; 10.1046/j.1525-1497.2003.20441.x; 10.1093/jamiaopen/ooaa006; 10.1093/jamiaopen/ooy012; 10.1097/01.ccm.0000508720.57494.7c; 10.1097/ccm.0000000000003439; 10.1097/pcc.0000000000002414; 10.1097/pcc.0000000000002942; 10.1097/pcc.0000000000002965; 10.1097/pcc.0b013e318198b02c; 10.1111/chd.12132; 10.1111/j.1744-6155.2008.00178.x; 10.1161/jaha.119.012637; 10.1186/cc10337; 10.1186/cc7998; 10.1542/hpeds.2021-006363; 10.1542/hpeds.2021-006471; 10.1542/peds.2009-0338; 10.21037/tp.2018.04.03; 10.2196/medinform.8680; 10.7326/m14-0698; 10.7748/paed.17.1.32.s27",
    "10.1038/s41598-024-55528-1" = "10.1001/jama.295.1.50; 10.1002/sim.1861; 10.1007/s10822-020-00314-0; 10.1016/j.aucc.2016.10.003; 10.1016/j.bj.2021.01.003; 10.1016/j.heliyon.2022.e10955; 10.1016/j.jcrc.2006.06.007; 10.1016/j.jcrc.2015.06.019; 10.1016/j.pedn.2012.12.002; 10.1016/j.pedn.2016.10.005; 10.1016/j.resplu.2022.100354; 10.1016/j.resuscitation.2008.09.019; 10.1016/j.resuscitation.2014.04.009; 10.1093/ije/dyq115; 10.1093/pch/16.3.e18; 10.1111/acem.12514; 10.1136/adc.2008.142026; 10.1136/adc.2010.187617; 10.1136/archdischild-2016-311088; 10.1136/bmjopen-2016-014497; 10.1136/bmjopen-2018-022105; 10.1177/0962280212473302; 10.1186/cc7998; 10.1371/journal.pone.0264184; 10.5546/aap.2020.eng.399")
  f$CrossrefDOI <- unname(crossref[f$DOI])
  stopifnot(!anyNA(f$CrossrefDOI))
  f$CitationSource <- ifelse(f$WorkID=="","OpenAlex export","OpenAlex API snapshot")
  f$LinkedReferences <- lengths(lapply(f$Refs,parts))
  f$CrossrefReferences <- lengths(lapply(f$CrossrefDOI,parts))
  f$LinkedReferences[f$LinkedReferences==0] <- NA_integer_
  f$CrossrefReferences[f$CrossrefReferences==0] <- NA_integer_
  emit(f[c("ID","DOI","WorkID","CitationSource","Retrieved","OAUpdated","ExportCitations","Citations",
           "LinkedReferences","CrossrefReferences")],"Citation_audit")
  emit(f[c("ID","DOI","Refs","CrossrefDOI")],"Reference_lists")
  broad <- z$Decision %in% c("Core","Sensitivity")
  by_year <- function(mask) as.integer(table(factor(d$Year[mask],levels=years)))
  years <- seq(min(as.integer(d$Year[broad])),max(as.integer(d$Year[broad])))
  compare <- data.frame(Year=years,Direct=by_year(keep & z$Endpoint=="Direct"),
                        Core=by_year(keep),Expanded=by_year(broad))
  emit(compare,"Sensitivity_years")
  emit(f[c("ID","Year","Title","DOI","Journal","Authors","Endpoint","Algorithm","Validation","Horizon","Notes","Countries","Institutions","Citations","LinkedReferences")],"Publications")
  yrs <- as.integer(f$Year)
  ys <- years
  annual <- data.frame(Year=ys,Publications=compare$Core,
    CitedData=vapply(ys,function(y)sum(yrs==y & !is.na(f$Citations)),integer(1)),
    MedianCitations=vapply(ys,function(y)median(f$Citations[yrs==y],na.rm=TRUE),numeric(1)))
  # Network counts and descriptive measures
  network <- function(e,name) {
    if (!nrow(e)) return(invisible(NULL))
    labels <- sort(unique(c(e$From,e$To)))
    A <- matrix(0,length(labels),length(labels),dimnames=list(labels,labels))
    A[cbind(match(e$From,labels),match(e$To,labels))] <- e[[3]]
    A <- A+t(A)
    stopifnot(all(diag(A)==0),sum(A)==2*sum(e[[3]]))
    group <- integer(nrow(A))
    for (i in seq_along(group)) if (!group[i]) {
      queue <- i
      group[i] <- max(group)+1L
      while (length(queue)) {
        u <- queue[1]
        more <- which(A[u,]>0 & group==0)
        group[more] <- group[i]
        queue <- c(queue[-1],more)
      }
    }
    nodes <- data.frame(Label=labels,Degree=rowSums(A>0),Strength=rowSums(A),
                        Component=group,row.names=NULL)
    emit(nodes[order(-nodes$Strength,nodes$Label),],paste0(name,"_nodes"))
    emit(data.frame(Nodes=nrow(A),Links=nrow(e),Components=max(group),
                    Density=round(nrow(e)/choose(nrow(A),2),4)),paste0(name,"_summary"))
  }
  # Crossref DOI overlap, calculated separately from OpenAlex work IDs
  cr <- lapply(f$CrossrefDOI,parts)
  pairs <- t(combn(which(lengths(cr)>0),2))
  shared <- apply(pairs,1,function(x)length(intersect(cr[[x[1]]],cr[[x[2]]])))
  ce <- data.frame(From=f$ID[pairs[,1]],To=f$ID[pairs[,2]],Shared=shared)
  emit(ce,"Crossref_pairs")
  network(ce[ce$Shared>0,],"Crossref_coupling")
  stopifnot(sum(shared)==sum(choose(as.numeric(table(unlist(cr))),2)))
  coverage<-data.frame()
  analyse<-function(x,name,net=FALSE,splitter=parts){
    lsx<-lapply(x,splitter)
    coverage<<-rbind(coverage,data.frame(Field=name,Available=sum(lengths(lsx)>0),Total=nrow(f)))
    if(!any(lengths(lsx))) return(invisible(NULL))
    freq<-sort(table(unlist(lsx)),decreasing=TRUE)
    tab<-data.frame(Label=names(freq),Publications=as.integer(freq))
    emit(tab,name)
    if(!net) return(invisible(NULL))
    terms<-names(freq)
    if(name %in% c("Cited_references","Crossref_refs")) {
      lsx <- lapply(lsx,intersect,y=terms[as.integer(freq)>=2])
    }
    # Sparse construction by publication. Each pair gains one per shared paper.
    edges<-lapply(lsx,function(v){
      if(length(v)<2) return(NULL)
      t(combn(sort(match(v,terms)),2))
    })
    e<-do.call(rbind,edges)
    if(is.null(e))return(invisible(NULL))
    edge<-aggregate(rep(1L,nrow(e)),list(From=terms[e[,1]],To=terms[e[,2]]),sum)
    names(edge)[3]<-"Weight"; edge<-edge[order(-edge$Weight),]
    emit(edge,paste0(name,"_edges"))
    network(edge,name)
  }
  analyse(f$Journal,"Sources",FALSE,function(x)x[nzchar(x)])
  analyse(f$Authors,"Authors",TRUE)
  analyse(f$Countries,"Countries",TRUE)
  analyse(f$Institutions,"Institutions",TRUE)
  analyse(tolower(f$AuthorKeywords),"Author_keywords",TRUE)
  analyse(tolower(f$OA_terms),"OpenAlex_terms",TRUE)
  analyse(tolower(f$MeSH),"MeSH")
  analyse(tolower(f$CENTRAL_terms),"CENTRAL_terms")
  # Interpretable text categories, matched once per document. These are mentions, not verified model use.
  pat<-c("Machine learning"="machine[- ]learning|\\bml\\b","Deep learning"="deep[- ]learning",
    "Neural network"="neural network|\\blstm\\b","Random forest"="random forest",
    "Boosting"="gradient boost|xgboost|lightgbm|catboost","Support vector machine"="support vector|\\bsvm\\b",
    "Early warning"="early warning|\\bpews\\b|\\bpcart\\b","Deterioration"="deteriorat",
    "Electronic health records"="electronic (health|medical) record|\\behrs?\\b",
    "External validation"="external(ly)? validat","Explainability"="explainab|shapley|\\bshap\\b")
  hit<-do.call(cbind,lapply(pat,function(pat1)grepl(pat1,paste(f$Title,f$Abstract),ignore.case=TRUE,perl=TRUE)))
  emit(data.frame(ID=f$ID,hit,check.names=FALSE),"Text_mentions")
  tm<-rowsum(hit*1,yrs)
  annual_terms<-tm[match(as.character(ys),rownames(tm)),,drop=FALSE]
  annual_terms[is.na(annual_terms)]<-0
  rownames(annual_terms) <- as.character(ys)
  emit(data.frame(Year=ys,annual_terms,check.names=FALSE),"Year_mentions")
  analyse(apply(hit,1,function(r)join(names(pat)[r])),"Text_concepts",TRUE)
  for(k in c("Algorithm","Validation","Endpoint","Horizon"))analyse(f[[k]],paste0("Coded_",k))
  if(any(f$Algorithm!=""&f$Validation!="")){
    v<-f[f$Algorithm!=""&f$Validation!="",]
    emit(v[c("ID","Algorithm","Validation")],"Coded_combinations")
  }
  cited<-f[!is.na(f$Citations),c("ID","Title","Year","Citations","WorkID","Retrieved")]
  emit(cited[order(-cited$Citations),],"Citations_ranked")
  analyse(f$CrossrefDOI,"Crossref_refs",TRUE)
  analyse(f$Refs,"Cited_references",TRUE)
  refs<-lapply(f$Refs,parts); rr<-which(lengths(refs)>0)
  if(length(rr)>1){
    mat<-t(combn(rr,2))
    w<-apply(mat,1,function(p)length(intersect(refs[[p[1]]],refs[[p[2]]])))
    ec<-data.frame(From=f$ID[mat[,1]],To=f$ID[mat[,2]],Shared=w)
    emit(ec[ec$Shared>0,],"Bibliographic_coupling")
    network(ec[ec$Shared>0,],"Coupling")
  }
  if(nrow(cited)){
    per_author <- lapply(which(!is.na(f$Citations)),function(i){
      v <- parts(f$Authors[i])
      if(length(v))data.frame(Author=v,Citations=f$Citations[i],MatchedPapers=1)
    })
    ac <- do.call(rbind,per_author)
    if(!is.null(ac)){
      ac <- aggregate(cbind(Citations,MatchedPapers)~Author,ac,sum)
      emit(ac[order(-ac$Citations),],"Author_citations")
    }
  }
  emit(coverage,"Analysis_coverage")
  emit(ec,"OpenAlex_pairs")
  # Cross-checks
  ref_counts <- table(unlist(refs))
  co <- tables$Cited_references_edges
  stopifnot(sum(annual$Publications)==nrow(f),sum(tables$Sources$Publications)==nrow(f),
            sum(tables$Screening_reasons$Count)==nrow(z),all(nzchar(z$Reason)),
            all(is.na(f$ExportCitations) | f$ExportCitations==f$Citations),
            all(f$LinkedReferences[rr]>0),all(f$Citations>=0),
            sum(ec$Shared)==sum(choose(as.numeric(ref_counts),2)),
            sum(co$Weight)==sum(vapply(refs,function(v)choose(sum(ref_counts[v]>=2),2),numeric(1))))
  summary <- data.frame(Measure=c("Core papers","Direct only","Sensitivity additions",
      "Excluded from main set","Citations","Median citations","Distinct OpenAlex references",
      "Co-citation links","Coupled pairs","Author keywords available"),
    Value=c(nrow(f),sum(compare$Direct),counts[2],sum(counts[2:3]),sum(f$Citations),
      median(f$Citations),length(ref_counts),nrow(co),sum(ec$Shared>0),sum(nzchar(f$AuthorKeywords))))
  emit(summary,"Summary")
  # Additional analyses for the five research questions
  annual$SnapshotTotal <- vapply(ys,function(y){
    if(!any(yrs==y)) return(NA_real_)
    sum(f$Citations[yrs==y])
  },numeric(1))
  emit(annual,"Annual")
  emit(data.frame(Source=quality$Source,Retrieved=quality$Records,
    Screened=vapply(quality$Source,function(s)sum(grepl(s,d$Source,fixed=TRUE)),integer(1)),
    Included=vapply(quality$Source,function(s)sum(grepl(s,f$Source,fixed=TRUE)),integer(1))),
    "Source_overlap")
  emit(as.data.frame(table(Sources=d$Source,Included=keep)), "Database_combinations")
  sample_row <- function(label,mask) {
    j <- match(d$ID[mask],f$ID)
    data.frame(Scenario=label,Papers=sum(mask),First=min(as.integer(d$Year[mask])),
      Last=max(as.integer(d$Year[mask])),Citations=if(anyNA(j))NA_real_ else sum(f$Citations[j]),
      IDs=join(d$ID[mask]))
  }
  scenarios <- rbind(sample_row("Transfer reported separately",keep & z$Endpoint=="Direct"),
    sample_row("Separate or qualified",keep & z$Endpoint!="Composite"),
    sample_row("Main analysis",keep),sample_row("Main plus mixed F-WIN population",keep | d$ID=="P0082"),
    sample_row("Main plus six broader candidates",broad))
  emit(scenarios,"Scope_scenarios")
  emit(data.frame(ID=f$ID,Source=f$Source,PMID=f$PMID,Country=f$Countries,
    Labels=f$Institutions,SourceAffiliation=gsub("[^ ;]+@[^ ;]+","[email removed]",f$Affiliation)),
    "Affiliation_evidence")
  contributions <- function(field) {
    labels <- if(field=="Journal") as.list(f$Journal) else lapply(f[[field]],parts)
    a <- do.call(rbind,lapply(seq_along(labels),function(i){
      v <- labels[[i]]
      if(length(v))data.frame(Label=v,Papers=1,Fractional=1/length(v),Citations=f$Citations[i])
    }))
    a <- aggregate(cbind(Papers,Fractional,Citations)~Label,a,sum)
    stopifnot(abs(sum(a$Fractional)-sum(lengths(labels)>0))<1e-8)
    a$Fractional <- round(a$Fractional,4)
    emit(a[order(-a$Papers,-a$Citations,a$Label),],paste0("Credit_",field))
  }
  for(k in c("Authors","Countries","Institutions","Journal")) contributions(k)
  emit(data.frame(ID=f$ID,Authors=lengths(lapply(f$Authors,parts)),
    Institutions=lengths(lapply(f$Institutions,parts)),Countries=lengths(lapply(f$Countries,parts)),
    International=lengths(lapply(f$Countries,parts))>1),"Collaboration")
  # Explore concept similarity using presence per paper, excluding singletons and ubiquitous terms
  emit(data.frame(Concept=names(pat),Pattern=unname(pat)),"Term_dictionary")
  m <- hit[,colSums(hit)>=2 & colSums(hit)<nrow(hit),drop=FALSE]*1
  common <- crossprod(m)
  similarity <- common/(outer(diag(common),diag(common),"+")-common)
  hc <- hclust(as.dist(1-similarity),method="average")
  clusters <- data.frame(Concept=colnames(m),Papers=colSums(m),
    TwoGroups=cutree(hc,2),ThreeGroups=cutree(hc,3),row.names=NULL)
  emit(clusters[hc$order,],"Concept_groups")
  emit(data.frame(Concept=colnames(m),round(similarity,3),check.names=FALSE),"Concept_Jaccard")
  # Sensitivity to one highly cited article
  emit(data.frame(Omitted=f$ID,Remaining=nrow(f)-1,Total=sum(f$Citations)-f$Citations,
    Median=vapply(seq_len(nrow(f)),function(i)median(f$Citations[-i]),numeric(1)),
    Direct=sum(f$Endpoint=="Direct")-(f$Endpoint=="Direct")),"Leave_one_out")
  emit(data.frame(Question=c("RQ1 Output and citations","RQ2 Contributors","RQ3 Collaboration",
      "RQ4 Themes","RQ5 Coverage gaps"),
    Tables=c("Annual, Citations_ranked, Leave_one_out","Credit tables, Affiliation_evidence",
      "Collaboration, Authors_edges, Institutions_edges","Text_mentions, Concept_groups, Author_keywords",
      "Scope_scenarios, Outcome_evidence, Analysis_coverage"),
    Interpretation=c("Citation snapshot by publication year. No historical citation series.",
      "Each distinct label receives one full credit or an equal fraction within a publication.",
      "Affiliation countries only. Single-country records produce no international edges.",
      "Average linkage on Jaccard distance. Two and three groups are exploratory cuts.",
      "Sparse coverage describes these exports only. Missing evidence cannot prove a field-wide gap.")),
      "Research_questions")
  stopifnot(all(f$PMID!=""),!any(f$TruncatedAuthors),sum(annual$SnapshotTotal,na.rm=TRUE)==sum(f$Citations),
    all(diag(similarity)==1),all(f$Endpoint %in% c("Direct","Composite","Qualified transfer")),
    all(z$Decision %in% c("Core","Exclude","Sensitivity")),!anyDuplicated(f$DOI),
    all(nzchar(z$Basis)),all(nzchar(z$Link)),nrow(tables$Evidence_19)==19)
  snapshot_info <- c(paste("openxlsx",packageVersion("openxlsx")),capture.output(sessionInfo()))
  z$AnalysisGroup <- z$Decision
  z$Decision <- z$PrimaryDecision
  z$PrimaryDecision <- NULL
  emit(z[,names(z)!="Abstract"],"Decisions_snapshot")
  tmp <- path("Screening.csv")
  write.csv(z,tmp,row.names=FALSE,na="",fileEncoding="UTF-8")
  bytes <- readBin(tmp,"raw",n=file.size(tmp))
  writeBin(c(as.raw(c(239,187,191)),bytes),tmp)
  stopifnot(nrow(readcsv(tmp))==nrow(z))

  # Figures
  draw <- function() {
    if (capabilities("cairo")) cairo_pdf(path("Figures.pdf"),width=10,height=6.5,onefile=TRUE)
    else pdf(path("Figures.pdf"),width=10,height=6.5,onefile=TRUE)
    on.exit(dev.off())
    navy <- "#173753"
    teal <- "#007C78"
    orange <- "#B4502C"
    page <- 0
    header <- function(title,sub) {
      page <<- page+1
      par(mar=rep(0,4),family="sans",xaxs="i",yaxs="i")
      plot.new()
      plot.window(c(0,100),c(0,100))
      rect(0,0,100,100,col="white",border=NA)
      text(5,95,"PAEDIATRIC INFORMATICS    /    EXPLORATORY BIBLIOMETRICS",adj=0,col=teal,font=2,cex=.77)
      text(95,95,sprintf("%02d",page),adj=1,col=teal,font=2)
      text(5,87,title,adj=0,col=navy,font=2,cex=1.55)
      text(5,80,sub,adj=0,col="#445D70",cex=.86)
      segments(5,75,95,75,col="#D3E1E6")
      text(5,4,"Automated screening   /   Export cohort   /   OpenAlex 30-31 Dec 2026",adj=0,col="#486276",cex=.72)
    }
    bars <- function(title,sub,labels,values,colour=teal) {
      header(title,sub)
      y <- 41+seq(1,-1,length.out=length(values))*min(27,5*(length(values)-1))
      last <- 48+42*values/max(1,values)
      h <- min(3,19/length(y))
      rect(48,y-h,last,y+h,col=colour,border=NA)
      text(46,y,substr(labels,1,48),adj=1,cex=.80,col=navy)
      text(last+1,y,values,adj=0,col=navy,font=2,cex=.82)
    }
    bars("Retrieval and screening","First three rows are successive stages. Included and excluded partition the screened records.",
         flow$Stage,flow$N,c(rep(navy,3),teal,orange))
    header("Publications by year","Nested counts. Expanded includes six additional candidates with uncertain eligibility.")
    x <- seq(9,92,length.out=nrow(compare))
    for (i in 1:3) {
      y <- compare[[i+1]]
      x0 <- x+(i-2)*2
      rect(x0-.85,16,x0+.85,16+10*y,col=c(orange,teal,navy)[i],border=NA)
      text(x0[y>0],19+10*y[y>0],y[y>0],col=navy,cex=.77)
    }
    segments(5,16,96,16,col="#95AEB6")
    text(x,12,years,col=navy,cex=.85)
    legend(5,73,c("Direct","Core","Expanded"),fill=c(orange,teal,navy),horiz=TRUE,bty="n",cex=.8)
    order_c <- order(-f$Citations)
    bars("Citations per publication","Counts are cumulative at the snapshot date. Older publications have had more time to accrue citations.",
         paste(f$ID,sub(",.*","",f$Authors),f$Year)[order_c],f$Citations[order_c],navy)
    for (key in c("Sources","Authors","Institutions","Countries","Author_keywords","Coded_Algorithm","Coded_Endpoint","Text_concepts")) {
      v <- head(tables[[key]],12)
      sub <- switch(key,Author_keywords=sprintf("%d papers supplied author keywords. Up to 12 shown.",sum(nzchar(f$AuthorKeywords))),
        Text_concepts="Title and abstract mentions may include comparators.",
        Institutions="Affiliation labels, subject to verification. Up to 12 shown.",
        Countries="Affiliations only. GB, KR and US denote the UK, South Korea and United States.",
        "Core publications per label. Up to 12 shown. A paper can contribute to several labels.")
      bars(gsub("_"," ",key),sub,v$Label,v$Publications)
    }
    for (key in c("Authors","Institutions","Author_keywords","Text_concepts","Cited_references","Coupling")) {
      nodes <- head(tables[[paste0(key,"_nodes")]],14)
      links <- if (key=="Coupling") ec else tables[[paste0(key,"_edges")]]
      header(if (key=="Cited_references") "OpenAlex co-citation | 6 papers" else if(key=="Coupling") "OpenAlex coupling | 6 papers" else gsub("_"," ",key), "Up to 14 linked nodes by strength. Line width shows shared counts. Colours indicate connected components.")
      angle <- seq(0,2*pi,length.out=nrow(nodes)+1)[-1]
      px <- 50+22*cos(angle)
      py <- 42+29*sin(angle)
      a <- match(links$From,nodes$Label)
      b <- match(links$To,nodes$Label)
      segments(px[a],py[a],px[b],py[b],col="#537B934F",lwd=.4+3*links[[3]]/max(links[[3]]))
      points(px,py,pch=21,bg=hcl.colors(max(nodes$Component),"Dark 3")[nodes$Component],
             col="white",cex=1+1.4*sqrt(nodes$Strength/max(nodes$Strength)))
      side <- ifelse(px>=50,1,-1)
      for (i in seq_along(px)) text(px[i]+side[i]*2.2,py[i],substr(nodes$Label[i],1,26),
                                    adj=if(side[i]>0) 0 else 1,cex=.72,col=navy)
    }
    bars("Outcome definition and scope","Each bar is a separate scenario. Only the main set is used for contribution and network tables.",
         scenarios$Scenario,scenarios$Papers,c(teal,teal,navy,orange,orange))
    header("Concepts mentioned in titles and abstracts","Each square represents one publication. Terms are ordered by Jaccard similarity. Grey indicates no match.")
    xt <- seq(42,90,length.out=nrow(m))
    yt <- seq(65,19,length.out=ncol(m))
    text(xt,71,f$ID,cex=.86,col=navy,font=2)
    for(i in seq_along(yt)){
      j <- hc$order[i]
      text(35,yt[i],colnames(m)[j],adj=1,col=navy,cex=.88)
      rect(xt-3.3,yt[i]-2.8,xt+3.3,yt[i]+2.8,border=NA,col=ifelse(m[,j]==1,teal,"#E6ECEF"))
    }
    text(5,10,"Concepts occurring in at least two but fewer than all publications. Mentions may refer to comparators.",adj=0,col=navy,cex=.75)
    bars("Citation sensitivity","Total citations remaining after omitting one paper at a time. Each bar contains six publications.",
      paste("Omit",f$ID,sub(",.*","",f$Authors)),tables$Leave_one_out$Total)
    page
  }
  pages <- draw()
  stopifnot(pages==20L,file.size(path("Figures.pdf"))>1000)

  # Project checklist and reading guide
  check <- data.frame(
    Task=c("Source exports","Search history","Cochrane totals","Deduplication","Eligibility",
      "Abstract availability","Endpoint classification","Author identity","Affiliation mapping",
      "Source normalisation","Annual output","Citation matching","Reference coverage","Collaboration",
      "Keyword coverage","Co-citation","Coupling","Sensitivity","Reproducibility","Submission"),
    Status=c("Checked","Limited","Limited","Checked","AI-assisted","Limited","Coded","Name-based","Mapped",
      "Processed","Checked","Checked","Limited","Descriptive","Limited","Checked","Checked",
      "Descriptive","Saved","Pending"),
    Evidence=c("Eight original files matched their checksums and paired export identifiers.",
      "Saved strings supplied. Exact execution logs and all search filters are unavailable.",
      "The screenshot showed 280 hits. CENTRAL contains 277. The difference of three cannot be attributed from the available files.",
      "Exact normalised DOI merge, residual PMID check and near-title review table. Different reports can overlap.",
      sprintf("All %d publications classified for the main analysis. %d sensitivity candidates count as exclusions in that analysis.",nrow(z),counts[2]),
      sprintf("%d of %d screened records contain abstracts.",sum(nzchar(d$Abstract)),nrow(d)),
      "Direct means transfer-specific results, including alongside other outcomes. Qualified and composite outcomes are separate.",
      "Distinct author name strings. No comprehensive identifier-based disambiguation.",
      "Selected institution labels mapped from reported affiliations. Hospital and university labels may overlap.",
      "Case and common journal variants consolidated. A tie does not identify a single leading journal.",
      "Year totals reconcile with the selected records.",
      "DOI-linked frozen OpenAlex data. Available overlapping export citation counts agree.",
      "OpenAlex and Crossref each cover six of seven papers with different omissions. Networks are separate. Missing lists are unknown.",
      "Full counting. Connected components describe connectivity, not thematic clusters.",
      "Use reported denominators. Provider terms, MeSH and author keywords remain separate.",
      "References appearing in two or more papers enter the network. Edge weights checked.",
      "Shared references across publication pairs independently reconciled.",
      "Expanded counts assess scope sensitivity only. Do not combine them with the core.",
      "Session, queries, source fingerprints and a complete R snapshot are retained.",
      "This report documents the analysis. It cannot certify search completeness or journal acceptance."))
  emit(check,"Checklist")
  first <- c("Summary","Research_questions","Scope_scenarios","Outcome_evidence","Checklist","Evidence_19","Selection_rules","Flow","Publications","Eligibility_checks","Sensitivity_years",
             "Citation_audit","Annual","Analysis_coverage","Screening_reasons")
  tables <- tables[c(first,setdiff(names(tables),first))]
  render <- function(x) {
    if (!nrow(x)) return("<p>No matching records.</p>")
    cells <- lapply(x,function(v) paste0("<td>",esc(ifelse(is.na(v),"",as.character(v))),"</td>"))
    paste0("<div><table><thead><tr>",paste0("<th>",esc(names(x)),"</th>",collapse=""),
      "</tr></thead><tbody>",paste0("<tr>",do.call(paste0,c(unname(cells),list(recycle0=TRUE))),"</tr>",collapse=""),
      "</tbody></table></div>")
  }
  details <- vapply(names(tables),function(k) paste0("<details",if(k=="Summary")" open" else "",
    "><summary>",gsub("_"," ",k)," (",nrow(tables[[k]]),")</summary>",render(tables[[k]]),"</details>"),"")
  html <- c('<!doctype html><html lang="en"><meta charset="utf-8"><title>Paediatric ICU transfer | Analysis</title>',
    '<style>body{max-width:1120px;margin:3em auto;padding:0 20px;font:16px/1.5 system-ui;color:#173753}h1{line-height:1.12}aside{background:#e9f5f3;border-left:5px solid #007c78;padding:16px}summary,a{color:#006961;font-weight:650}summary{cursor:pointer;padding:12px}details{border-bottom:1px solid #d5e1ec}div{overflow:auto;max-height:58vh}table{border-collapse:collapse;width:100%;font-size:14px}th,td{text-align:left;padding:8px;min-width:80px;max-width:480px;vertical-align:top;overflow-wrap:anywhere}th{background:#173753;color:white;position:sticky;top:0}tr:nth-child(even){background:#eff5f8}pre{white-space:pre-wrap}</style>',
    '<body><b>PAEDIATRIC INFORMATICS &nbsp; / &nbsp; EXPLORATORY BIBLIOMETRICS</b>',
    '<h1>Machine learning for predicting unplanned ICU transfer among hospitalised children</h1>',
    sprintf('<aside><b>%d retrieved &nbsp; / &nbsp; %d screened &nbsp; / &nbsp; %d included &nbsp; / &nbsp; %d excluded</b><br>Among exclusions, %d broader candidates are used only for sensitivity counts. See the 19-record evidence log and selection rules below.</aside>',nrow(raw),nrow(d),nrow(f),sum(!keep),counts[2]),
    '<p><a href="PICU_Figures.pdf">Figures</a> &nbsp; <a href="PICU_Screening.csv">Screening log</a></p>',
    '<h2>Methods and interpretation</h2>',
    '<p>Population, concept and context were hospitalised children, machine learning prediction of unplanned ICU transfer and ward care. The unit was a publication. PubMed, OpenAlex and CENTRAL exports were merged by normalised DOI. Records without DOI were retained. The scope is limited to these files.</p>',
    '<p>Rule-based screening used titles and available abstracts with AI-assisted, record-specific amendments after inspecting the results. The 19 previously undecided cases have explicit decisions. Insufficient evidence led to exclusion and could cause false negatives. There was no independent full-text screening. Review the evidence and selection rules before submission.</p>',
    '<p>OpenAlex citation counts use the RAPID export from 30 December and six API records from 31 December 2026. Crossref DOI lists were obtained on 31 December 2026. OpenAlex lacks the RAPID list and Crossref lacks a usable P0034 DOI list. Missing lists are unknown. Co-citation uses references present in at least two papers within each source. Coupling counts shared references. Network summaries omit isolates. All maps are exploratory.</p>',
    '<p>Direct means a separate transfer analysis. Shin et al. report it in Figure 5B. Qualified transfer also requires critical deterioration. Composites combine transfer with other events. The direct-only subset uses the endpoint labels shown below. Sensitivity counts include candidates with broader or ambiguous transfer definitions. Countries reflect affiliations. The analysis counts each distinct label once per publication. Network link weights count shared papers, or shared references for coupling. A component is a connected group. The charts display at most 14 linked nodes ranked by strength.</p>',
    sprintf('<p>Across %d core publications (%d to %d), the median citation count was %.1f. The six available OpenAlex reference lists contained %d distinct linked references. Citation totals reflect exposure time. A missing year in the selected set cannot establish absence of research. Small networks cannot support stable field-wide rankings or strong claims about research gaps.</p>',nrow(f),min(yrs),max(yrs),median(f$Citations),length(ref_counts)),
    '<p>Validation and model annotations are selective. Text mentions may refer to comparators. No pooled performance estimates were calculated. This project checklist is separate from the <a href="https://doi.org/10.1186/s13643-023-02410-2">BIBLIO reporting guideline</a>.</p>',
    sprintf('<p>Of %d papers, %d evaluated transfer separately, %d required accompanying deterioration and %d used composite outcomes. The direct subset had %d citations. The most cited paper contributed %.1f%% of all citations.</p>',nrow(f),sum(f$Endpoint=="Direct"),sum(f$Endpoint=="Qualified transfer"),sum(f$Endpoint=="Composite"),scenarios$Citations[1],100*max(f$Citations)/sum(f$Citations)),
    '<p>Annual citation totals group cumulative counts by publication year. Concept groups use average linkage on Jaccard distances between binary term profiles. Singleton and universal terms were excluded from this clustering. Neither group count is a validated taxonomy. Contribution tables split fractional credit equally across distinct labels per paper.</p>',
    '<p>The supplied search screenshot showed 280 Cochrane hits. Only 277 CENTRAL records were exported. The difference is unexplained. Database overlap counts are non-additive. All record-specific amendments and citation snapshots in this script apply only to the fingerprinted inputs.</p>',
    '<h2>Checks and results</h2>',details,
    '<details><summary>Search strings supplied with the exports</summary><pre>',esc(queries),'</pre></details></body></html>')
  writeLines(enc2utf8(html),path("Report.html"),useBytes=TRUE)
  writeLines(c(paste("Run",Sys.time()),snapshot_info),path("Session.txt"))
  saveRDS(list(records=raw,merged=d,screening=z,core=f,tables=tables,queries=queries,
               session=snapshot_info),path("Analysis.rds"))
  if (requireNamespace("openxlsx",quietly=TRUE)) {
    tryCatch({
      wb <- openxlsx::createWorkbook()
      style <- openxlsx::createStyle(fgFill="#173753",fontColour="white",textDecoration="bold")
      for (k in names(tables)) {
        a <- tables[[k]]
        openxlsx::addWorksheet(wb,k,gridLines=FALSE)
        openxlsx::writeData(wb,k,a,headerStyle=style,withFilter=nrow(a)>0)
        openxlsx::freezePane(wb,k,firstRow=TRUE)
        widths <- vapply(a,function(x) min(65,max(14,nchar(as.character(x))+2,na.rm=TRUE)),numeric(1))
        openxlsx::setColWidths(wb,k,seq_along(a),pmax(widths,nchar(names(a))+3))
      }
      openxlsx::saveWorkbook(wb,path("Tables.xlsx"),overwrite=TRUE)
    },error=function(e) {
      unlink(path("Tables.xlsx"))
      warning("Excel export failed. All tables remain in the HTML report. ",conditionMessage(e))
    })
  } else message("All tables are in the HTML report. Excel copy requires openxlsx.")
  # Publish only after all core files have been generated.
  outputs <- list.files(work,pattern="^PICU_",full.names=TRUE)
  stopifnot(length(outputs)==6L,all(file.size(outputs)>0),all(nchar(names(tables))<=31))
  stopifnot(identical(openxlsx::getSheetNames(path("Tables.xlsx")),names(tables)))
  saved_run <- readRDS(path("Analysis.rds"))
  csv_check <- readcsv(path("Screening.csv"))
  stopifnot(identical(csv_check$ID,saved_run$screening$ID),
    identical(csv_check$Decision,saved_run$screening$Decision),
    setequal(csv_check$ID[csv_check$Decision=="Include"],f$ID))
  dest <- file.path(out,basename(outputs))
  saved <- file.exists(dest)
  if (any(saved & file.access(dest,2)!=0)) stop("Close any open PICU output files and retry.")
  backup <- tempfile("backup_")
  stopifnot(dir.create(backup))
  if (any(saved) && !all(file.copy(dest[saved],backup))) stop("Could not back up existing files.")
  copied <- file.copy(outputs,dest,overwrite=TRUE)
  if (!all(copied) || !all(unname(tools::md5sum(outputs))==unname(tools::md5sum(dest)))) {
    if (any(saved)) file.copy(list.files(backup,full.names=TRUE),out,overwrite=TRUE)
    stop("Output files could not be updated. Close Excel or the PDF viewer and retry.")
  }
  unlink(backup,recursive=TRUE)
  print(scenarios[,1:5],row.names=FALSE)
  message("Saved ",length(dest)," files. Open ",file.path(out,"PICU_Report.html"))
  invisible(summary)
}

run_picu(input_dir,output_dir)
