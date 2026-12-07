
PATH <- 'PATH TO <Trait>_AdmixProps.csv'

trait_name <- '<Trait>'

trait_props_df <- read.table(PATH, sep=',', header = TRUE)

par(mar = c(5, 6, 4, 2))
boxplot(trait_all_sets,
        main = paste0("Boxplot of Admixture Proportions in ",trait_name),
        ylab = "Admixture Proportion in\nTarget Population",
        xlab = "Auxiliary Populations",
        col = c("red", "blue", "green"))
