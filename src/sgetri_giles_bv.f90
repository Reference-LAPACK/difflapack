!  SGETRI_BV: Vector reverse mode for Y = inv(A) (batch cotangents on Y).
!
!  Same as NDIR independent SGETRI_B with shared inv(A) in A.
!  =====================================================================
SUBROUTINE SGETRI_BV(N, A, ADB, LDA, INFO, NDIR)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, LDA, NDIR
  INTEGER, INTENT(OUT) :: INFO
  REAL, INTENT(IN) :: A(LDA, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  REAL, INTENT(INOUT) :: adb(NDIR, LDA, N)
  REAL, ALLOCATABLE :: WTMP(:, :)

  INTEGER :: IDIR
  REAL, PARAMETER :: ONE = 1.0e0, MONE = -1.0e0, ZERO = 0.0e0
  REAL :: adb_dir(LDA, N)

  EXTERNAL :: SGEMM

  INFO = 0
  IF (N < 0 .OR. NDIR < 1) THEN
    INFO = -1
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF

  ALLOCATE(WTMP(LDA, N))

  DO IDIR = 1, NDIR
    adb_dir(:, :) = adb(IDIR, :, :)
    CALL SGEMM('T', 'N', N, N, N, ONE, A, LDA, adb_dir, LDA, ZERO, WTMP, LDA)
    CALL SGEMM('N', 'T', N, N, N, MONE, WTMP, LDA, A, LDA, ZERO, adb_dir, LDA)
    adb(IDIR, :, :) = adb_dir(:, :)
  END DO

  DEALLOCATE(WTMP)

END SUBROUTINE SGETRI_BV
