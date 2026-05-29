!  DPTSVX_BV: Vector reverse — one DPTTRS with NRHS*NDIR, then DD, ED per direction.
!
! =====================================================================
SUBROUTINE DPTSVX_BV(N, NRHS, DF, EF, DD, ED, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(IN) :: DF(*), EF(*), X(LDX, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(OUT) :: dd(NDIR, N), ED(NDIR, MAX(1, N - 1))
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(NDIR, LDB, NRHS)

  INTEGER :: I, J, K, IDIR, NM1
  DOUBLE PRECISION :: BTMP(LDB, NRHS)

  EXTERNAL :: DPTTRS

  INFO = 0
  NM1 = N - 1

  DO IDIR = 1, NDIR
    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = BDB(IDIR, I, K)
      END DO
    END DO
    CALL DPTTRS(N, NRHS, DF, EF, BTMP, LDB, INFO)
    IF (INFO /= 0) RETURN
    DO K = 1, NRHS
      DO I = 1, N
        BDB(IDIR, I, K) = BTMP(I, K)
      END DO
    END DO
  END DO

  DO IDIR = 1, NDIR
    DO I = 1, N
      dd(IDIR, I) = 0.0D0
      DO K = 1, NRHS
        dd(IDIR, I) = dd(IDIR, I) - bdb(IDIR, I, K)*X(I, K)
      END DO
    END DO
    IF (NM1 >= 1) THEN
      DO J = 1, NM1
        ed(IDIR, J) = 0.0D0
        DO K = 1, NRHS
          ed(IDIR, J) = ed(IDIR, J) - bdb(IDIR, J, K)*X(J + 1, K) - bdb(IDIR, J + 1, K)*X(J, K)
        END DO
      END DO
    END IF
  END DO
END SUBROUTINE DPTSVX_BV
