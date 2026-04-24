!  SGETRF_DV: Vector forward mode for square SGETRF (multiple tangent directions).
!
!  One SGETRF; for each direction, the same pushforward as SGETRF_D using WORK(:,:,:,idir).
!  Stack vs heap: see DGETRF_DV.
!
!  =====================================================================
SUBROUTINE SGETRF_DV(M, N, A, AD, LDA, IPIV, INFO, NDIR)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: M, N, LDA, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(OUT) :: IPIV(*)
  REAL, INTENT(INOUT) :: A(LDA, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  REAL, INTENT(INOUT) :: AD(NDIR, LDA, N)
  REAL, ALLOCATABLE :: WORK_h(:, :, :, :)

  INTEGER(KIND=8), PARAMETER :: STACK_MAX_ELEM = 1048576_8
  INTEGER(KIND=8) :: need_dp
  LOGICAL :: use_heap

  EXTERNAL :: SGETRF, SLASWP, STRSM, STRMM

  INFO = 0
  IF (M < 0) THEN
    INFO = -1
    RETURN
  END IF
  IF (N < 0) THEN
    INFO = -2
    RETURN
  END IF
  IF (M /= N) THEN
    INFO = -3
    RETURN
  END IF
  IF (LDA < MAX(1, M)) THEN
    INFO = -5
    RETURN
  END IF
  IF (NDIR < 1) THEN
    INFO = -8
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF

  need_dp = INT(LDA, KIND=8)*INT(N, KIND=8)*4_8*INT(NDIR, KIND=8)
  use_heap = need_dp > STACK_MAX_ELEM

  CALL SGETRF(M, N, A, LDA, IPIV, INFO)
  IF (INFO /= 0) THEN
    RETURN
  END IF

  ! Direction-first arrays make fixed-IDIR slabs strided. Use a contiguous per-direction
  ! temporary for BLAS/LAPACK helper calls inside the loop.
  CALL SGETRF_DV_DIRS()

CONTAINS

  SUBROUTINE SGETRF_DV_DIRS()

    INTEGER :: IDIR, I, J
    REAL, PARAMETER :: ONE = 1.0e0

    DO IDIR = 1, NDIR
      BLOCK
        REAL :: WDIR(LDA, N, 3)

        DO J = 1, N
          DO I = 1, N
            WDIR(I, J, 1) = AD(IDIR, I, J)
          END DO
        END DO

        CALL SLASWP(N, WDIR(1, 1, 1), LDA, 1, N, IPIV, 1)
        CALL STRSM('L', 'L', 'N', 'U', N, N, ONE, A, LDA, WDIR(1, 1, 1), LDA)
        CALL STRSM('R', 'U', 'N', 'N', N, N, ONE, A, LDA, WDIR(1, 1, 1), LDA)

        DO J = 1, N
          DO I = 1, N
            IF (I > J) THEN
              WDIR(I, J, 2) = WDIR(I, J, 1)
            ELSE
              WDIR(I, J, 2) = 0.0e0
            END IF
          END DO
        END DO
        CALL STRMM('L', 'L', 'N', 'U', N, N, ONE, A, LDA, WDIR(1, 1, 2), LDA)

        DO J = 1, N
          DO I = 1, N
            IF (I <= J) THEN
              WDIR(I, J, 3) = WDIR(I, J, 1)
            ELSE
              WDIR(I, J, 3) = 0.0e0
            END IF
          END DO
        END DO
        CALL STRMM('R', 'U', 'N', 'N', N, N, ONE, A, LDA, WDIR(1, 1, 3), LDA)

        DO J = 1, N
          DO I = 1, N
            IF (I > J) THEN
              AD(IDIR, I, J) = WDIR(I, J, 2)
            ELSE
              AD(IDIR, I, J) = WDIR(I, J, 3)
            END IF
          END DO
        END DO
      END BLOCK
    END DO
  END SUBROUTINE SGETRF_DV_DIRS

END SUBROUTINE SGETRF_DV
