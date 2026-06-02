!  DGETRF_DV: Vector forward mode for square DGETRF (multiple tangent directions).
!
!  One DGETRF; for each direction, the same pushforward as DGETRF_D using WORK(:,:,:,idir).
!  Stack vs heap: WORK is LDA x N x 4 x NDIR; use stack when element count <= STACK_MAX_ELEM.
!
!  =====================================================================
SUBROUTINE DGETRF_DV(M, N, A, AD, LDA, IPIV, INFO, NDIR)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: M, N, LDA, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(OUT) :: IPIV(*)
  DOUBLE PRECISION, INTENT(INOUT) :: A(LDA, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(INOUT) :: ad(NDIR, LDA, N)
  DOUBLE PRECISION, ALLOCATABLE :: WORK_h(:, :, :, :)

  INTEGER(KIND=8), PARAMETER :: STACK_MAX_ELEM = 1048576_8
  INTEGER(KIND=8) :: need_dp
  LOGICAL :: use_heap

  EXTERNAL :: DGETRF, DLASWP, DTRSM, DTRMM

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

  CALL DGETRF(M, N, A, LDA, IPIV, INFO)
  IF (INFO /= 0) THEN
    RETURN
  END IF

  IF (.NOT. use_heap) THEN
    BLOCK
      DOUBLE PRECISION :: WORK(NDIR, LDA, N, 4)
      CALL DGETRF_DV_DIRS(WORK)
    END BLOCK
  ELSE
    ALLOCATE(WORK_h(NDIR, LDA, N, 4))
    CALL DGETRF_DV_DIRS(WORK_h)
    DEALLOCATE(WORK_h)
  END IF

CONTAINS

  SUBROUTINE DGETRF_DV_DIRS(WORK)
    ! WORK is direction-first for convention, but fixed-IDIR slices are strided.
    ! Use a contiguous per-direction temporary for BLAS calls.
    DOUBLE PRECISION :: WORK(NDIR, LDA, N, 4)

    INTEGER :: IDIR, I, J
    DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0

    DO IDIR = 1, NDIR
      BLOCK
        DOUBLE PRECISION :: WDIR(LDA, N, 3)
        DO J = 1, N
          DO I = 1, N
            WDIR(I, J, 1) = ad(IDIR, I, J)
          END DO
        END DO

        CALL DLASWP(N, WDIR(1, 1, 1), LDA, 1, N, IPIV, 1)
        CALL DTRSM('L', 'L', 'N', 'U', N, N, ONE, A, LDA, WDIR(1, 1, 1), LDA)
        CALL DTRSM('R', 'U', 'N', 'N', N, N, ONE, A, LDA, WDIR(1, 1, 1), LDA)

        DO J = 1, N
          DO I = 1, N
            IF (I > J) THEN
              WDIR(I, J, 2) = WDIR(I, J, 1)
            ELSE
              WDIR(I, J, 2) = 0.0d0
            END IF
          END DO
        END DO
        CALL DTRMM('L', 'L', 'N', 'U', N, N, ONE, A, LDA, WDIR(1, 1, 2), LDA)

        DO J = 1, N
          DO I = 1, N
            IF (I <= J) THEN
              WDIR(I, J, 3) = WDIR(I, J, 1)
            ELSE
              WDIR(I, J, 3) = 0.0d0
            END IF
          END DO
        END DO
        CALL DTRMM('R', 'U', 'N', 'N', N, N, ONE, A, LDA, WDIR(1, 1, 3), LDA)

        DO J = 1, N
          DO I = 1, N
            IF (I > J) THEN
              ad(IDIR, I, J) = WDIR(I, J, 2)
            ELSE
              ad(IDIR, I, J) = WDIR(I, J, 3)
            END IF
          END DO
        END DO
      END BLOCK
    END DO
  END SUBROUTINE DGETRF_DV_DIRS

END SUBROUTINE DGETRF_DV
