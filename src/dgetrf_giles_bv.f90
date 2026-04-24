!  DGETRF_BV: Vector reverse mode for square DGETRF (batch cotangents).
!
!  Same mathematics as NDIR independent DGETRF_B calls; one factorization state in A.
!
!  WORK must be dimension (LDA, N, 4, NDIR).
!  =====================================================================
SUBROUTINE DGETRF_BV(M, N, A, ADB, LDA, IPIV, INFO, NDIR, WORK)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: M, N, LDA, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(IN) :: A(LDA, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(INOUT) :: adb(NDIR, LDA, N)
  ! WORK is provided by callers; its per-direction slices are strided in memory when
  ! NDIR is the leftmost dimension, so we use a contiguous per-direction temporary
  ! for BLAS calls and only use WORK as scratch storage.
  DOUBLE PRECISION, INTENT(INOUT) :: WORK(NDIR, LDA, N, 4)

  INTEGER :: IDIR, I, J
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0

  EXTERNAL :: DLASWP, DGEMM, DTRSM

  INFO = 0
  IF (NDIR < 1) THEN
    INFO = -1
    RETURN
  END IF
  IF (M < 0 .OR. N < 0) THEN
    INFO = -1
    RETURN
  END IF
  IF (M /= N) THEN
    INFO = -2
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF

  DO IDIR = 1, NDIR
    BLOCK
      DOUBLE PRECISION :: WDIR(LDA, N, 4)
      DO J = 1, N
        DO I = 1, N
          IF (I > J) THEN
            WDIR(I, J, 1) = adb(IDIR, I, J)
          ELSE
            WDIR(I, J, 1) = 0.0d0
          END IF
          IF (I <= J) THEN
            WDIR(I, J, 2) = adb(IDIR, I, J)
          ELSE
            WDIR(I, J, 2) = 0.0d0
          END IF
        END DO
      END DO

      DO J = 1, N
        DO I = 1, N
          IF (I > J) THEN
            WDIR(I, J, 4) = A(I, J)
          ELSE IF (I == J) THEN
            WDIR(I, J, 4) = 1.0d0
          ELSE
            WDIR(I, J, 4) = 0.0d0
          END IF
        END DO
      END DO

      CALL DGEMM('T', 'N', N, N, N, ONE, WDIR(1, 1, 4), LDA, WDIR(1, 1, 1), LDA, &
           0.0d0, WDIR(1, 1, 3), LDA)

      DO J = 1, N
        DO I = 1, N
          IF (I <= J) THEN
            WDIR(I, J, 4) = A(I, J)
          ELSE
            WDIR(I, J, 4) = 0.0d0
          END IF
        END DO
      END DO

      CALL DGEMM('N', 'T', N, N, N, ONE, WDIR(1, 1, 2), LDA, WDIR(1, 1, 4), LDA, &
           0.0d0, WDIR(1, 1, 1), LDA)

      DO J = 1, N
        DO I = 1, N
          IF (I <= J) THEN
            WDIR(I, J, 3) = WDIR(I, J, 1)
          END IF
        END DO
      END DO

      CALL DTRSM('L', 'L', 'T', 'U', N, N, ONE, A, LDA, WDIR(1, 1, 3), LDA)
      CALL DTRSM('R', 'U', 'T', 'N', N, N, ONE, A, LDA, WDIR(1, 1, 3), LDA)
      CALL DLASWP(N, WDIR(1, 1, 3), LDA, 1, N, IPIV, -1)

      DO J = 1, N
        DO I = 1, N
          adb(IDIR, I, J) = WDIR(I, J, 3)
        END DO
      END DO
    END BLOCK
  END DO

END SUBROUTINE DGETRF_BV
