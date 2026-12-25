C...JETSET's random number function RLU, which the JETSET 7.4 source of eic/pepsi leaves to the
C...program: here CERNLIB's RNDM, the generator MILOU uses for its own angles.
      FUNCTION RLU(IDUMMY)
  100 RLU=RNDM(IDUMMY)
      IF(RLU.LE.0.0.OR.RLU.GE.1.0) GOTO 100
      RETURN
      END
