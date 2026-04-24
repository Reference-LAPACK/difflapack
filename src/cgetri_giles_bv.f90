!  CGETRI_BV: Vector reverse mode for Y = inv(A) (batch cotangents on Y).
!
!  Same as NDIR independent CGETRI_B with shared inv(A) in A.
!  =====================================================================
SUBROUTINE CGETRI_BV(N, A, ADB, LDA, INFO, NDIR)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, LDA, NDIR
  INTEGER, INTENT(OUT) :: INFO
  COMPLEX, INTENT(IN) :: A(LDA, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX, INTENT(INOUT) :: adb(NDIR, LDA, N)
  COMPLEX, ALLOCATABLE :: WTMP(:, :)

  INTEGER :: IDIR
  COMPLEX, PARAMETER :: ONE = (1.0e0, 0.0e0), MONE = (-1.0e0, 0.0e0), ZERO = (0.0e0, 0.0e0)
  COMPLEX :: adb_dir(LDA, N)

  EXTERNAL :: CGEMM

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
    CALL CGEMM('C', 'N', N, N, N, ONE, A, LDA, adb_dir, LDA, ZERO, WTMP, LDA)
    CALL CGEMM('N', 'C', N, N, N, MONE, WTMP, LDA, A, LDA, ZERO, adb_dir, LDA)
    adb(IDIR, :, :) = adb_dir(:, :)
  END DO

  DEALLOCATE(WTMP)

END SUBROUTINE CGETRI_BV
