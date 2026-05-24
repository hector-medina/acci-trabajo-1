mpiexec --mca btl_vader_single_copy_mechanism none -n 4  ./svd     -file /scratch/Seminario_ACCI/A32_30.petsc \
                        -fileb /scratch/Seminario_ACCI/b32_30_forbild.petsc \
                        -filex x_svd_32.m \
                        -svd_nsv 200 \
                        -svd_max_it 1000 \
                        -svd_tol 1e-8 \
                        -svd_monitor \
                        -svd_view \
                        -svd_converged_reason

