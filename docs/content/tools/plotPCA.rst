:orphan:

plotPCA
=======

.. contents:: 
    :local:

.. argparse::
   :ref: deeptools.plotPCA.parse_arguments
   :prog: plotPCA
   :nodefault:


Background
^^^^^^^^^^^

Principal component analysis (PCA) can be used, for example, to determine whether **samples display greater variability** between experimental conditions than between replicates of the same treatment. PCA is also useful to identify unexpected patterns, such as those caused by batch effects or outliers.
Principal components represent the directions along which the variation in the data is maximal, so that the information (e.g., read coverage values) from thousands of regions can be represented by just a few dimensions.

.. note:: PCA is not designed to identify unknown groupings or clustering and given an unexpected result, it is up to the researcher to determine the experimental or technical reason underlying the principal components.

Current Flex output reports sample scores using standardized features.
Principal component values and eigenvalues can differ from deepTools 3.5.1
on the same input.

``--legacy-loadings`` uses regions as observations and samples as variables.
It standardizes each sample using the sample standard deviation and reports
the right singular vectors as sample loadings. The output table reports
squared singular values, following deepTools 3.5.1. Component signs can
vary between SVD implementations. The input archive format is the same
for both modes.

Usage example
^^^^^^^^^^^^^^^

``plotPCA`` needs the compressed ``numpy array`` output from either :doc:`multiBamSummary` or :doc:`multiBigwigSummary`

.. code:: bash

    $ deepTools2.0/bin/plotPCA -in readCounts.npz \
    -o PCA_readCounts.png \
    -T "PCA of read counts"

After perfoming the PCA on the values supplied as the input, ``plotPCA`` will sort the principal components according to the amount of variability of the data that they explain. Based on this, you will obtain two plots:

* the eigenvalues of the **top two principal components**
* the **Scree plot** for the top five principal components where the bars represent the amount of variability explained by the individual factors and the red line traces the amount of variability is explained by the individual components in a cumulative manner

.. image:: ../../images/test_plots/PCA_readCounts.png
