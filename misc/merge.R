#!/usr/bin/env Rscript
# merge gloss 
################################################################################
library( 'tidyverse' )

# get gloss data
gl <- read_csv( 'antonym_gloss_en.csv', show_col_types = FALSE )
gl$approx_count <- NULL
head( gl )


# get df
df <- read_csv( 'antonym_sets.csv', show_col_types = FALSE )
head( df )

# positive
dfp <- df |> 
        select( subspace, positive, positive_count ) |>
        rename( lemma_nfd = positive, count = positive_count ) 
    
mp <- merge( gl, dfp )

# clean positive version
data1 <- mp |> mutate( label = paste0( lemma_nfd, ' (', gloss_en, ')' ) ) |>
    select( subspace, label, count ) |>
    arrange( subspace, desc( count ) )


# negative
dfn <- df |> 
    select( subspace, negative, negative_count ) |>
    rename( lemma_nfd = negative, count = negative_count ) 

mn <- merge( gl, dfn )

# clean negative version
data2 <- mn |> mutate( label = paste0( lemma_nfd, ' (', gloss_en, ')' ) ) |>
    select( subspace, label, count ) |>
    arrange( subspace, desc( count ) ) |>
    select( label, count ) |>
    rename( labeln = label, countn = count )

# output
out <- cbind( data1, data2 )

head( out )

# write to output
readr::write_tsv( out, file = 'merged_table.tsv', quote = 'all' )
