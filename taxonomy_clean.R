# another way to clean up taxonomy (i.e. add higher taxonomic ranks where lower ones could not be identified, clean up "uncultured", "unidentified" identifications)
#but try code in phyloseq_explore.R first

#based on here
#https://github.com/joey711/phyloseq/issues/850

#function to replace bad taxon names with higher taxonomic rank

fix_bad_taxa <- function(ps_obj, bad_tax_list = c("NA")){
  #convert phyloseq object as a data frame
  tax.clean <- data.frame(tax_table(ps_obj))
  
  #change everything to characters - is this necessary? yes, apparently.
  for (i in 1:7){ tax.clean[,i] <- as.character(tax.clean[,i])}
  
  #remove prefixes from 16S classification, only need for Kingdom, i.e. d__Bacteria
  tax.clean[,1] <- gsub("d__", "", tax.clean[,1])
  
  #change NA identifications or __ to empty string
  tax.clean[is.na(tax.clean)] <- ""
  tax.clean[tax.clean=="__"] <- ""

  #replaces "bad" taxon name with an empty string
  for (bad in bad_tax_list){
    tax.clean[] <- data.frame(lapply(tax.clean, function(x) {
      gsub(bad, "", x)
    }))
  }

  #for everything that is "", use the name for the previous taxon
  #and will fill this downwards for the rest of the taxonomic levels

  for (i in 1:nrow(tax.clean)){
    if (tax.clean[i,2] == ""){
      Kingdom <- paste("unidentified_", tax.clean[i,1], sep = "")
      tax.clean[i, 2:7] <- Kingdom
    } else if (tax.clean[i,3] == ""){
      Phylum <- paste("unidentified_", tax.clean[i,2], sep = "")
      tax.clean[i, 3:7] <- Phylum
    } else if (tax.clean[i,4] == ""){
      Class <- paste("unidentified_", tax.clean[i,3], sep = "")
      tax.clean[i, 4:7] <- Class
    } else if (tax.clean[i,5] == ""){
      Order <- paste("unidentified_", tax.clean[i,4], sep = "")
      tax.clean[i, 5:7] <- Order
    } else if (tax.clean[i,6] == ""){
      Family <- paste("unidentified_", tax.clean[i,5], sep = "")
      tax.clean[i, 6:7] <- Family
    } else if (tax.clean[i,7] == ""){
      tax.clean$Species[i] <- paste("unidentified",tax.clean$Genus[i], sep = "_")
    }
  }


  #replace cleaned taxonomy back into phyloseq object
  tax_table(ps_obj) <- as.matrix(tax.clean)
  
  return(ps_obj)

}


#copy phyloseq object to new variable name
ps_curated <- ps

#check taxa names in each rank to see which names need fixing or replacing
get_taxa_unique(ps, "Species")

#make list of names to fix, to find the string as a regular expression
#add names as needed 
fix_names = c("NA", "uncultured[_A-Za-z0-9]+", "metagenome[_A-Za-z0-9]+", "[_A-Za-z0-9]+metagenome", "hydrothermal_vent", "unidentified")

#run fix_bad_taxa function
ps_curated <- fix_bad_taxa(ps_curated, bad_tax_list = fix_names)
#check new names
get_taxa_unique(ps_curated, "Species")


