!  DPTSVX_D: Forward tangent after DPTSVX (tridiagonal factor in DF, EF; solution in X).
!  dX = T^{-1}(dB - dT X) via DPTTRS.  RFS ignored.
!
!  =====================================================================
SUBROUTINE DPTSVX_D(N, NRHS, DD, DE, DF, EF, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(IN) :: DD(N), DE(MAX(1, N - 1)), DF(*), EF(*), X(LDX, *)
  DOUBLE PRECISION, INTENT(INOUT) :: BD(LDB, *)

  INTEGER :: I, IR, INFO_RS

  EXTERNAL :: DPTTRS

  INFO = 0
  DO IR = 1, NRHS
    DO I = 1, N
      BD(I, IR) = BD(I, IR) - DD(I)*X(I, IR)
      IF (N > 1) THEN
        IF (I > 1) BD(I, IR) = BD(I, IR) - de( I - 1)*X(I - 1, IR)
        IF (I < N) BD(I, IR) = BD(I, IR) - de( I)*X(I + 1, IR)
      END IF
    END DO
  END DO
  CALL DPTTRS(N, NRHS, DF, EF, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE DPTSVX_D
