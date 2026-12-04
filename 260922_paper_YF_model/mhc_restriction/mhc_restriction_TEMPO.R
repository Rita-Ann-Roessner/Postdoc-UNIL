library(TEMPOtrain)

# score B1302_YF-specific TCRs, are they really not reactive towards A0201_YF
# Train tempo on A0201_YF TCR motif atlas data
# score 3 B1302_YF-specific TCRs

# TEMPOtrain needs a 'model' column in input.pred (the raw file only has 'id'),
# otherwise it warns "No model in input.pred". Add one, then score

predictor <- TEMPOtrain(input.train = "A0201_LLWNGPMAV.csv",
              input.pred = "mhc_restriction_TEMPO_input.csv",
              build.prank = T, compute.prank = T, write.data.pred = T, filename.pred='mhc_restriction_TEMPO_output.csv')


