library(readxl)


## Configuration section
# raw phenotype files, adjust file names as needed
les_ad_pheno_filename_raw <- "test/les_ad_pheno.raw.csv"
les_pso_pheno_filename_raw <- "test/les_pso_pheno.raw.csv"

# validated phenotype files, adjust file names as needed
les_ad_pheno_filename <- "input/les_ad_pheno.csv"
les_pso_pheno_filename <- "input/les_pso_pheno.csv"

if (!dir.exists("input")) dir.create("input")
if (!dir.exists("output")) dir.create("output")

## Validation of phenotypic data
get_valid_vars<-function(x, d){
	b<-rep(F, ncol(x))
	for(i in 1:ncol(x)){
		if(is.element(colnames(x)[i], d$variable_name)){
			tmp<-x[,colnames(x)[i]]
			b[i]<-all(eval(parse(text=gsub("X", "tmp", d$specification[d$variable_name==colnames(x)[i]]))))
		}
	}
	if(sum(!b)>0) warning(paste0(
		"Some variables do not match the specification: ", 
		paste0(colnames(x)[!b], collapse=", "), 
		" (n=", sum(!b), "). Please correct the phenotype data for incorporation in later analysis steps."
	))
	colnames(x)[b]
}

#read data dictionary
x_dictionary<-read_xlsx(
	path="data/dictionary.xlsx",
	sheet="dictionary", 
	range=NULL, 
	col_names=T, 
	col_types=NULL
)
vars_ad<-x_dictionary$variable_name[x_dictionary$disease%in%c("AD/Pso", "AD")]
vars_pso<-x_dictionary$variable_name[x_dictionary$disease%in%c("AD/Pso", "Pso")]

#validate AD phenotypic data
x_ad<-read.table(file=les_ad_pheno_filename_raw, header=T, sep=",", quote="\"", dec=".")
vars_ad_valid<-get_valid_vars(x=x_ad, d=x_dictionary[x_dictionary$variable_name%in%vars_ad,])
write.table(
	x=x_ad[,vars_ad_valid], 
	file=les_ad_pheno_filename, 
	quote=T, sep=",", dec=".", row.names=F, col.names=T
)

#validate Pso phenotypic data
x_pso<-read.table(file=les_pso_pheno_filename_raw, header=T, sep=",", quote="\"", dec=".")
vars_pso_valid<-get_valid_vars(x=x_pso, d=x_dictionary[x_dictionary$variable_name%in%vars_pso,])
write.table(
	x=x_pso[,vars_pso_valid], 
	file=les_pso_pheno_filename, 
	quote=T, sep=",", dec=".", row.names=F, col.names=T
)
