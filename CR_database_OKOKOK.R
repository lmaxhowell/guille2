library("DBI")
library("RSQLite")
library(dplyr)
library(lubridate) # for dates
library(ggplot2)
library(tidyr)

## Environment
# setwd("C:/Users/Blanca/Desktop/CosasEnLancaster/Lancaster26/Jonas/")
setwd("D:/Users/04599307C/Documents/AATo_COPY/Lancaster26/Jonas/")

## Done! Not run!
# ## Conect to the file
# con <- dbConnect(SQLite(), "AukLab.db")
# 
# ## Tables are the good ones
# tables <- dbGetQuery(con, "
#   SELECT name, type
#   FROM sqlite_master
#   ORDER BY type, name
# ")
# 
# tables
# 
# ## La base de todo (ls tablas reales)
# tablas_reales <- tables$name[tables$type == "table"]
# 
# all_info <- lapply(tablas_reales, function(tabla) {
#   dbReadTable(con, tabla)
# })
# 
# names(all_info) <- tablas_reales
# 
# save(all_info, file="all_info.RData")

## Take all the individuals RINGED in the AukLab
## And also those resighted in the AukLab but
## ringed in the beach
## Database with all the information
load("all_info.RData")

################
## Ringings
################
## AukLab: ”0014HYLL” in the “Lokal” field
df.ring <- all_info[["Ringings"]]

## Only AukLab
df.ring.AUK <- df.ring[df.ring$Lokal=="0014HYLL",]

## extract the ringing year
time <- df.ring.AUK$DateTime
ringYear <- year(ymd_hms(time))
df.ring.AUK$ringYear <- ringYear

## Take Ring, Age, and ring year
rings.AUK <- df.ring.AUK[,c("Ring", "Age", "ringYear")]
rings.AUK$Age %>% table(.)
rings.AUK$ringYear %>% min(.)
rings.AUK$ringYear %>% max(.)
rings.AUK$RingPlace <- "Auk"

#################
## Resightings
#################
df.resight <- all_info[["ResightingsAuklab"]]
df.resight %>% dim(.)

## Take only the unique years
## First transform to years
years <- year(ymd_hms(df.resight$DateTime))
years %>% table(.)
df.resight$resightYear <- years

## Take only 1 observation/year
uniq.resight <- df.resight[!duplicated(df.resight[, c("Ring", "resightYear")]), ]
uniq.resight %>% dim(.)

## Take Ring,and resight year
resight.AUK <- uniq.resight[,c("Ring", "resightYear")]
unique(resight.AUK$Ring) %>% length(.)
resight.AUK$resightYear %>% min(.)
resight.AUK$resightYear %>% max(.)

####################
## BREEDERS
####################
## Sometimes we have breeders but not resightings
## We need to merge this information
## PairIDYr: Breeding pairs per year with location
## PairIndividuals: Links individual birds to breeding pairs
## ChickIDPair: Links chicks to parent pairs
## IndSex: Molecular sexing results
df.BreedPAIRS <- all_info[["PairIDYr"]]
df.BreedPAIRS %>% head(.)
unique(df.BreedPAIRS$PairID) %>% length(.)

df.ringPAIRS <- all_info[["PairIndividuals"]]
df.ringPAIRS %>% head(.)
unique(df.ringPAIRS$PairID) %>% length(.)

uniq.AD.breed <- df.ringPAIRS$Ring %>% unique(.)
uniq.AD.breed %>% length(.)

## Take breeding year
BreedYear <- sapply(strsplit(df.ringPAIRS$PairID, "-"), `[`, 3)
BreedYear <- as.numeric(BreedYear)
df.ringPAIRS$BreedYear <- BreedYear

## Take PairID, Ring, BreedYear
breed.PairID <- df.ringPAIRS[,c("Ring", "PairID", "BreedYear")]
breed.PairID$BreedYear %>% min(.)
breed.PairID$BreedYear %>% max(.)

############################
## JOIN ALL!
############################
## Who have been resighted/recorded as breeder BUT
## NOT ringed in the AukLab?
ringsVec <- unique(rings.AUK$Ring)
breedVec <- unique(breed.PairID$Ring)
resigVec <- unique(resight.AUK$Ring)

which(ringsVec %in% resigVec) %>% length(.) # 221
which(ringsVec %in% breedVec) %>% length(.) # 120

## Check coincidences between resight and breed
which(resigVec %in% breedVec) %>% length(.) # 232
which(breedVec %in% resigVec) %>% length(.) # 232

## Que breeders no estan en resightings
breedNOTresig <- breedVec[!breedVec %in% resigVec]
breedNOTresig %in% ringsVec 

anti_join(resight.AUK, rings.AUK, by = "Ring")
anti_join(breed.PairID, rings.AUK, by = "Ring")

## Join one by one
rings.AUK <- rings.AUK %>%
  mutate(in_rings = TRUE)

resight.AUK <- resight.AUK %>%
  mutate(in_resight = TRUE)

breed.PairID <- breed.PairID %>%
  mutate(in_breed = TRUE)

dfI <- full_join(
  rings.AUK,
  resight.AUK,
  by = "Ring"
)

dfII <- full_join(
  dfI,
  breed.PairID,
  by = "Ring"
)


dfII <- dfII %>%
  mutate(
    in_rings   = ifelse(is.na(in_rings), FALSE, in_rings),
    in_resight = ifelse(is.na(in_resight), FALSE, in_resight),
    in_breed   = ifelse(is.na(in_breed), FALSE, in_breed)
  )


dfII <- dfII %>%
  mutate(
    sourceDB = case_when(
      in_rings   ~ "ringsAUKdb",
      in_resight ~ "resigDB",
      in_breed   ~ "BreedDB",
      TRUE       ~ NA_character_
    )
  )

## Check all in_rings are ringed in the Auk
table(dfII$RingPlace, dfII$in_rings) # great!

## Resightings in rings
temp <- dfII %>%
  filter(in_resight & !in_rings)

unique(temp$Ring) %>% length(.) ## 556 NOT in rings

## Breeders in rings
temp2 <- dfII %>%
  filter(in_breed & !in_rings)

unique(temp2$Ring) %>% length(.) # 115 NOT in rings

## Individuals without ringing year
dfII %>%
  group_by(Ring) %>%
  summarise(
    ever_in_rings = any(in_rings)
  ) %>%
  count(ever_in_rings) # 567

## Which rings...
rings_sin_ringYear <- dfII %>%
  group_by(Ring) %>%
  summarise(
    no_ringYear = all(is.na(ringYear)),
    .groups = "drop"
  ) %>%
  filter(no_ringYear) %>%
  pull(Ring)

## Check the other rings
ringedOUT <- all_info[["Ringings"]]
ringedOUT %>% head(.)

## Transform ringing year
time <- ringedOUT$DateTime
ringYear <- year(ymd_hms(time))
ringedOUT$ringYear <- ringYear

ringedOUT$ringYear %>% min(., na.rm=T)
ringedOUT$ringYear %>% max(., na.rm=T)

## Take ringYear, Ring, Lokal, Age
ringedOUTb <- ringedOUT[,c("Ring", "ringYear",
                           "Lokal", "Age")]

## Transform Lokal to ringPlace
names(ringedOUTb)[3] <- "RingPlace"

## Take it!
infoRingOut <- ringedOUTb %>%
  filter(Ring %in% rings_sin_ringYear)

## Join
RinResDB <- dfII %>%
  left_join(
    infoRingOut,
    by = "Ring",
    suffix = c("", "_aux")
  ) %>%
  mutate(
    Age       = coalesce(Age, Age_aux),
    RingPlace = coalesce(RingPlace, RingPlace_aux),
    ringYear  = coalesce(ringYear, ringYear_aux)
  ) %>%
  select(-ends_with("_aux"))

# nrow(dfII) == nrow(RinResDB)

RinResDB$RingPlace %>% table(.)
RinResDB$ringYear %>% summary(.)

temp <- RinResDB[(RinResDB$ringYear==2025),]

## We have 
unique(temp$Ring) %>% length(.)

RinResDB <- RinResDB[RinResDB$ringYear!=2025,]
unique(RinResDB$Ring) %>% length(.)

## How many ringed in the Auk and elsewhere?
temp <- RinResDB[!duplicated(RinResDB$Ring),]
temp$RingPlace %>% table(.)

temp$Age %>% table(.)

temp$ringYear %>% summary(.)
temp$resightYear %>% summary(.)
temp$BreedYear %>% summary(.)

which(temp$BreedYear==2010)

## How many without resighitng information?
which(is.na(temp$resightYear) & 
        is.na(temp$BreedYear)) %>% length(.)

## Rings
temp[is.na(temp$resightYear) & 
       is.na(temp$BreedYear),]$Ring

which(is.na(temp$resightYear) & !is.na(temp$BreedYear)) %>% length(.)
which(is.na(temp$BreedYear) & !is.na(temp$resightYear)) %>% length(.)
which(!is.na(temp$BreedYear) & !is.na(temp$resightYear)) %>% length(.)

## How many without breeding information?

## Take the information we want to save
RinResDB.fin <- RinResDB[,c("Ring", "Age", "ringYear",
                            "RingPlace", "resightYear",
                            "PairID", "BreedYear")]

RinResDB.fin %>% head(.)
RinResDB.fin[RinResDB.fin$Ring=="8114378",]

## Table resightings/breeding by year
resight_summary <- RinResDB.fin %>%
  filter(!is.na(resightYear)) %>%
  distinct(Ring, resightYear) %>%      # unique rings by year
  count(resightYear, name = "n") %>%
  rename(year = resightYear) %>%
  mutate(type = "Resight")

breed_summary <- RinResDB.fin %>%
  filter(!is.na(BreedYear)) %>%
  distinct(Ring, BreedYear) %>%         # unique rings by year
  count(BreedYear, name = "n") %>%
  rename(year = BreedYear) %>%
  mutate(type = "Breeding")

## Mismo year de breeding and resighting
same_year_DB <- RinResDB.fin %>%
  filter(!is.na(resightYear), !is.na(BreedYear)) %>%
  filter(resightYear == BreedYear) %>%
  distinct(Ring, year = resightYear)

same_year_summary <- same_year_DB %>%
  count(year, name = "n") %>%
  mutate(type = "Resight + Breeding")

summary_all <- bind_rows(
  resight_summary,
  breed_summary,
  same_year_summary
)

## Plot it!
years <- 2010:2025
summary_all <- summary_all %>%
  right_join(
    expand.grid(
      year = years,
      type = c("Resight", "Breeding", "Resight + Breeding")
    ),
    by = c("year", "type")
  ) %>%
  mutate(n = ifelse(is.na(n), 0, n))

library(ggplot2)

ggplot(summary_all, aes(x = year, y = n, fill = type)) +
  geom_col(position = "dodge") +
  scale_x_continuous(breaks = 2010:2025) +
  scale_fill_manual(
    values = c(
      "Resight" = "steelblue",
      "Breeding" = "darkorange",
      "Resight + Breeding" = "darkgreen"
    )
  ) +
  theme_bw() +
  labs(
    x = "Year",
    y = "Number of unique rings",
    fill = "",
    title = "Unique individuals per year"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )

## Improving database
RinResDB.clean <- RinResDB.fin %>%
  group_by(Ring) %>%
  do({
    df <- .
    
    # T¡Years
    res_yrs <- unique(df$resightYear[!is.na(df$resightYear)])
    brd_df  <- distinct(df, BreedYear, PairID) %>% filter(!is.na(BreedYear))
    
    event_years <- sort(unique(c(res_yrs, brd_df$BreedYear)))
    
    # First year
    start_year <- min(
      c(res_yrs, brd_df$BreedYear),
      na.rm = TRUE
    )
    
    if (is.infinite(start_year)) {
      # Never seen
      years <- df$ringYear[1]
    } else {
      years <- event_years
    }
    
    tibble(
      Ring       = df$Ring[1],
      Age        = df$Age[1],
      ringYear   = df$ringYear[1],
      RingPlace  = df$RingPlace[1],
      year       = years,
      resightYear = ifelse(years %in% res_yrs, years, NA_integer_),
      BreedYear   = ifelse(years %in% brd_df$BreedYear, years, NA_integer_),
      PairID      = brd_df$PairID[match(years, brd_df$BreedYear)]
    )
  }) %>%
  ungroup() %>%
  select(-year)

RinResDB.clean <- as.data.frame(RinResDB.clean)
RinResDB.clean[RinResDB.clean$Ring=="8114378",]
RinResDB.fin[RinResDB.fin$Ring=="AAB288",]

## Save the databases
save(RinResDB.fin, file="RinResDB.fin.RData")
save(RinResDB.clean, file="RinResDB.clean.RData")

###############
RinResDB.fin[RinResDB.fin$Ring=="ACT676",]

## Load it
load("RinResDB.clean.RData")

#################
## NEW DATABASE!
#################
RinResDB.clean <- RinResDB.clean %>%
  mutate(year = coalesce(BreedYear, resightYear))

RinResDB.clean2 <- RinResDB.clean %>%
  mutate(year = as.numeric(year)) %>%   # numeric
  group_by(Ring) %>%
  mutate(
    last_seen_year = if (all(is.na(year))) NA_real_ else max(year, na.rm = TRUE),
    seen_after = case_when(
      is.na(year) ~ NA,                          # keeps NA if year is NA
      is.na(last_seen_year) ~ NA,                
      TRUE ~ year < last_seen_year
    )
  ) %>%
  ungroup()


## CUT THE DATABASE TO CHICKS and only born from 2010!
data <- RinResDB.clean2 %>% filter(Age==0 &
                                     ringYear>=2010)

RinResDB.clean2 %>% dim(.) # 2274   
data %>% dim(.)

## Observable estates: Non-breeder, B1, LB(loyal successfull breeder)
## L_B: loyal unsuccessfull breeder; LB_: loyal unsuccessfull breeder
## L_B_: disloyal unsuccessfull breeder
## unobservable: sKIP AND Emigrate
## Set B1 (if any)

## CREATE THE MATRICES
matrix.AukLab <- as.data.frame(matrix(0,ncol=length(2010:2025)+1, 
                                      nrow=c(length(unique(data$Ring)))))
colnames(matrix.AukLab) <- c(2010:2025,"ID")
matrix.AukLab$ID <- unique(data$Ring)

## Unique idnividuals in data
aux <- unique(data[, c("Ring", "ringYear")])

## Look for the ringYear of each ID
yr <- aux$ringYear[match(matrix.AukLab$ID, aux$Ring)]
col_year <- match(as.character(yr), names(matrix.AukLab))

# Put 1 in the year column
matrix.AukLab2 <- matrix.AukLab
row_idx <- seq_len(nrow(matrix.AukLab2))
col_idx <- match(as.character(yr), names(matrix.AukLab2))

matrix.AukLab2[cbind(row_idx, col_idx)] <- 1

# ## B1
# library(dplyr)
# 
# aux.B1 <- data %>%
#   group_by(Ring) %>%
#   summarise(
#     BreedYear = if(all(is.na(BreedYear))) NA_real_ else min(BreedYear, na.rm = TRUE),
#     .groups = "drop"
#   )
# 
# yr.B1 <- aux.B1$BreedYear[match(matrix.AukLab2$ID, aux.B1$Ring)]
# col_year.B1 <- match(as.character(yr.B1), names(matrix.AukLab2))
# 
# # Solo filas con año válido
# idx <- which(!is.na(col_year.B1))
# matrix.AukLab2[cbind(idx, col_year.B1[idx])] <- "B1"
# 
## Breeding times, is B
matrix.AukLab3 <- matrix.AukLab2

for(id in unique(data$Ring)) {

  # Todos los años de cría del individuo
  years <- unique(data$BreedYear[data$Ring == id])

  # Quitar NAs
  years <- years[!is.na(years)]

  if(length(years) == 0) next
  # min_year <- min(years)
  # otros_years <- years[years != min_year]

  # Matrix Rows for each individual
  filas <- which(matrix.AukLab3$ID == id)

  # Marcar todos los años
  matrix.AukLab3[filas, as.character(years)] <- "B"
}

## Include resighting information
aux.last <- data |>
  dplyr::filter(
    !is.na(resightYear),
    is.na(BreedYear) | resightYear != BreedYear
  ) |>
  dplyr::distinct(Ring, resightYear)

## Include in the matrix
matrix.AukLab4 <- matrix.AukLab3

for(i in seq_len(nrow(aux.last))) {
  matrix.AukLab4[
    matrix.AukLab4$ID == aux.last$Ring[i],
    as.character(aux.last$resightYear[i])
  ] <- 1
  
}


## Now distinguish between successful breeder or not
##############################
## BREEDING SUCCESS
##############################
load("all_info.RData")
breed_data <- all_info[["BreedingData"]]
breed_data$BreedSucc

## Sacar el year
year <- sapply(strsplit(breed_data$PairID, "-"), `[`, 3) %>% as.numeric(.)
breed_data$year <- year

## We can have more than 1 breedSucc/year (reposicion)
breed_attempts <- breed_data %>%
  select(PairID, year, BrAttempt, BreedSucc)

breed_attempts[breed_attempts$PairID=="Rost-3-2018-1",]
breed_attempts$BrAttempt %>% table(.)

breed_year_result <- breed_data %>%
  group_by(PairID, year) %>%
  summarise(
    BreedSucc = ifelse(
      all(is.na(BreedSucc)),
      NA,
      max(BreedSucc, na.rm = TRUE)
    ),
    .groups = "drop"
  )

## Include that information
## First join with data
data2 <- data %>% 
  left_join(
    breed_year_result,
    by = c("PairID" = "PairID",
           "BreedYear" = "year")
  )

## WE TRANSFORM THE NAs TO 0 (17)
data2[(is.na(data2$BreedSucc)) & !is.na(data2$BreedYear),]$BreedSucc <- 0


# ## Include that information on the matrix
# matrix.AukLab5 <- matrix.AukLab4
# 
# aux.BS <- data2 %>%
#   select(Ring, PairID) %>%
#   distinct() %>%
#   left_join(breed_year_result, by = "PairID")
# 
# ## Eliminar casos sin información de éxito reproductor
# # ## Si es NA LO CONSIDERAMOS UNSUCCESSFUL!!!
# # aux.BS2 <- aux.BS %>%
# #   filter(!is.na(BreedSucc)) # 522 with information and 19 with NA
# aux.BS2 <- aux.BS
# 
# aux.BS2$valor <- case_when(
#   aux.BS2$BreedSucc == 1 ~ "BS",
#   !is.na(aux.BS2$PairID) & !is.na(aux.BS2$year) ~ "BU",
#   TRUE ~ NA_character_
# )
# 
# ## Filtramos por los individuos NO reproducotres
# ## Si hay B1 no cambiamos nada!
# aux2 <- aux.BS2[!is.na(aux.BS2$year) & !is.na(aux.BS2$valor), ]
# 
# for(i in seq_len(nrow(aux2))) {
#   filas <- which(matrix.AukLab5$ID == aux2$Ring[i])
#   col <- as.character(aux2$year[i])
#   if(matrix.AukLab5[filas, col] != "B1") {
#     matrix.AukLab5[filas, col] <- aux2$valor[i]
#   }
# }
# 
# 
# ## Chequear
# rings_MISS_bs <- c("AAT449", "ABH830", "ACD269", "ACD832", "ACH054",
#                    "ACJ194", "ACP756", "ACP976", "ACX881", "ADA513",
#                    "ADB690", "ADE001", "ADE020", "ADE028", "ADE030",
#                    "ADE094", "ADG432", "ADG433", "ADG580", "ADG585",
#                    "ADG646", "ADK095", "ADN764", "ADN792", "ADN794",
#                    "ADP126", "AEB031")
# 
# matrix.AukLab5[matrix.AukLab5$ID %in% rings_MISS_bs,] %>% dim(.)
# 
# ids <- matrix.AukLab5[matrix.AukLab5$ID %in% rings_MISS_bs,]$ID

## Hay 17, pero de ellas first breeding es: 6. Asi que solo 10 NAs transopfrmamos a 0's
## ACD269, ACD832, ADA513, ADE020, ADN792, ADN794, ADP126


## Ahora DIVORCES
########################
## DIVORCES
########################
## Create a new column
# 1️ Crear identificador estable por PairID
pair_lookup <- data2 %>%
  filter(!is.na(PairID)) %>%
  distinct(PairID, Ring) %>%
  group_by(PairID) %>%
  summarise(
    NEWpairID = {
      rings <- sort(unique(Ring))
      if (length(rings) == 1) {
        paste0(rings, "-NA")
      } else {
        paste(rings, collapse = "-")
      }
    },
    .groups = "drop"
  )

## How many with NAs?
whoWITHna <- as.data.frame(pair_lookup %>%
                             filter(!is.na(NEWpairID) & grepl("-NA", NEWpairID)))

unique(whoWITHna$NEWpairID) %>% length(.) #96
unique(pair_lookup$NEWpairID) %>% length(.) # 155

# 2️ Unirlo a la base original
data3 <- data2 %>%
  left_join(pair_lookup, by = "PairID") %>%
  mutate(
    NEWpairID = ifelse(
      is.na(BreedYear),
      NA_character_,
      NEWpairID
    )
  )


## Mas
events <- data3 %>%
  filter(!is.na(BreedYear)) %>%
  arrange(Ring, BreedYear) %>%
  group_by(Ring) %>%
  mutate(
    estado = case_when(
      row_number() == 1 ~ "B1",
      
      NEWpairID == lag(NEWpairID) & BreedSucc == 0 ~ "LUB",
      NEWpairID == lag(NEWpairID) & BreedSucc == 1 ~ "LSB",
      
      NEWpairID != lag(NEWpairID) & BreedSucc == 0 ~ "DUB",
      NEWpairID != lag(NEWpairID) & BreedSucc == 1 ~ "DSB"
    )
  ) %>%
  ungroup()

## Incluirlo en la matriz
# matrix.AukLab5 <- matrix.AukLab4
# 
# for(i in seq_len(nrow(events))) {
#   matrix.AukLab5[
#     matrix.AukLab5$ID == events$Ring[i],
#     as.character(events$year[i])
#   ] <- events$estado[i]
#   
# }

matrix.AukLab5 <- matrix.AukLab4

for(i in seq_len(nrow(events))) {
  fila <- which(matrix.AukLab5$ID == events$Ring[i])
  col  <- as.character(events$BreedYear[i])
   if(matrix.AukLab5[fila, col] == "B") {
    matrix.AukLab5[fila, col] <- events$estado[i]
   }
}



new_data_AUK <- matrix.AukLab5

save(new_data_AUK, file="new_data_AUK.RData")

## Check
load("new_data.RData")

who <- which(new_data == "BU", arr.ind = TRUE) %>% as.data.frame(.)
ids_error <- new_data[who$row,]$ID


load("new_data_AUK.RData")

table(unlist(new_data_AUK[ , !names(new_data_AUK) %in% "ID"]))


