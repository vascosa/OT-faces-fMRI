* Encoding: UTF-8.
* Open participant_data.csv (top folder) in SPSS first, as DataSet1.
DATASET ACTIVATE DataSet1.
* The 15 clusters of Table 2 and the sub-rows of the two contrast clusters.
GLM Happy_CMAL Happy_SFAL Happy_AmygdalaL Fearful_LBAL_574239 Fearful_SFAL_542139 Fearful_SFAL_397509
          FearfulNeutral_LBAR_Fearful FearfulNeutral_LBAR_Neutral Happy_CMAR Happy_LBAR Fearful_LBAL_166027
           Fearful_AmygdalaL Fearful_SFAL_241260 Fearful_SFAL_336018 Fearful_SFAL_483627 HappyNeutral_CMAL_Happy HappyNeutral_CMAL_Neutral
 BY Group WITH meanFD Age
  /METHOD=SSTYPE(3)
  /INTERCEPT=INCLUDE
  /PLOT=PROFILE(Group) TYPE=BAR ERRORBAR=CI MEANREFERENCE=NO
  /EMMEANS=TABLES(Group) WITH(meanFD=MEAN Age=MEAN) COMPARE ADJ(LSD)
  /CRITERIA=ALPHA(.05)
  /DESIGN=meanFD Age Group.

* The two contrast rows of Table 2 (fearful > neutral, happy > neutral) are differences of their sub-rows.
COMPUTE FearfulNeutral_LBAR_diff = FearfulNeutral_LBAR_Fearful - FearfulNeutral_LBAR_Neutral.
COMPUTE HappyNeutral_CMAL_diff = HappyNeutral_CMAL_Happy - HappyNeutral_CMAL_Neutral.
EXECUTE.
GLM FearfulNeutral_LBAR_diff HappyNeutral_CMAL_diff BY Group WITH meanFD Age
  /METHOD=SSTYPE(3)
  /INTERCEPT=INCLUDE
  /EMMEANS=TABLES(Group) WITH(meanFD=MEAN Age=MEAN) COMPARE ADJ(LSD)
  /CRITERIA=ALPHA(.05)
  /DESIGN=meanFD Age Group.
