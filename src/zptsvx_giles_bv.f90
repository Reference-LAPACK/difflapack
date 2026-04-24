!  ZPTSVX_BV
!  =====================================================================
SUBROUTINE ZPTSVX_BV(N, NRHS, DF, EF, DD, ED, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(IN) :: DF(*)
  COMPLEX*16, INTENT(IN) :: EF(*), X(LDX, *)
  DOUBLE PRECISION, INTENT(OUT) :: DD(NDIR, N)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX*16, INTENT(OUT) :: ED(NDIR, MAX(1, N - 1))
  COMPLEX*16, INTENT(INOUT) :: BDB(NDIR, LDB, NRHS)

  INTEGER :: I, J, K, IDIR, NM1
  COMPLEX*16 :: BTMP(LDB, NRHS)

  EXTERNAL :: ZPTTRS

  INFO = 0
  NM1 = N - 1

  DO IDIR = 1, NDIR
    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = BDB(IDIR, I, K)
      END DO
    END DO
    CALL ZPTTRS('L', N, NRHS, DF, EF, BTMP, LDB, INFO)
    IF (INFO /= 0) RETURN
    DO K = 1, NRHS
      DO I = 1, N
        BDB(IDIR, I, K) = BTMP(I, K)
      END DO
    END DO
  END DO

  DO IDIR = 1, NDIR
    DO I = 1, N
      dd(IDIR, I) = 0.0d0
      DO K = 1, NRHS
        dd(IDIR, I) = dd(IDIR, I) - DBLE(DCONJG(bdb(IDIR, I, K))*X(I, K))
      END DO
    END DO
    IF (NM1 >= 1) THEN
      DO J = 1, NM1
        ed(IDIR, J) = (0.0d0, 0.0d0)
        DO K = 1, NRHS
          ed(IDIR, J) = ed(IDIR, J) - bdb(IDIR, J + 1, K)*DCONJG(X(J, K)) - DCONJG(bdb(IDIR, J, K))*X(J + 1, K)
        END DO
      END DO
    END IF
  END DO
END SUBROUTINE ZPTSVX_BV
