import zebrafishAnatomy from '../assets/zebrafish-anatomy.png';
import vagusHcrExample from '../assets/vagus-hcr-example.png';


export default function Writeup() {
  return (
    <article className="writeup">
      <section className="writeup-section">
        <h2 className="writeup-heading">Background &amp; Motivation</h2>
        <p>
          Animal nervous systems are complex and essential to life. Developmental
          neuroscience is concerned with the processes that give rise to nervous systems
          and allow for diverse animal physiologies and behavioral repertoires. The
          nervous system is constituted by two broad classes of cells: glia and neurons.
          Within these broad categories, these cell types can be further subdivided into
          subclasses depending on their morphology and their functions in neural circuits.
          To understand how a cell is &ldquo;fated&rdquo; during development to take on a
          particular shape and function, developmental neuroscientists can examine its
          transcriptome, or the collection of genes that are actively expressed by a cell.
        </p>
        <p>
          Veronica is researching how the vagus motor nerve is specified during
          development. The vagus motor nerve is a collection of vagus motor neurons that
          innervate diverse tissues in the body, ranging from the muscles of the throat
          and soft palate to the heart, lungs, and organs of the GI tract. The vagus
          regulates various important functions, such as speech, swallowing, heart rate,
          respiration, and digestion. Injury to the vagus nerve or improper innervation
          (&ldquo;crossed wires&rdquo;) caused by developmental conditions can seriously
          perturb these functions. In order to develop targeted therapies for conditions
          caused by vagus nerve dysfunction, a better understanding of normal vagus motor
          nerve patterning is necessary.
        </p>
        <p>
          To understand the developmental processes that instruct distinct classes of
          vagus motor neurons to target their axons to the correct tissues (e.g. throat
          muscles vs. the heart), Veronica is examining the transcriptomes of vagus motor
          neurons. She is using the zebrafish, a small transparent vertebrate, as a model
          organism. In larval zebrafish, the cell bodies of vagus motor neurons are
          collected into a vagus motor nucleus that is located in the hindbrain of the
          animal. From the hindbrain, vagus motor neurons project their axons in a large
          bundle that splits in the head periphery to innervate &ldquo;throat&rdquo;
          muscles (pharyngeal arch muscles) or the visceral organs. Below is a side view
          of a larval zebrafish at 3 days-post-fertilization (&ldquo;3dpf&rdquo;) with
          these anatomical structures labeled:
        </p>
        <figure className="writeup-figure">
          <img src={zebrafishAnatomy} alt="Side view of a 3dpf larval zebrafish with the vagus motor nucleus, viscera, pharyngeal arches, eye, and mouth labeled." />
        </figure>
        <p>
          It is already known that the vagus motor nerve is topographically organized (in
          both humans and zebrafish), such that the positions of vagus motor neuron cell
          bodies correspond to the positions of tissues they innervate. For example,
          neurons in the anterior portion of the vagus motor nucleus innervate the more
          anterior pharyngeal arch muscles, while neurons in the posterior portion of the
          nucleus innervate the more posterior viscera. Thus, examining where different
          genes are expressed in the vagus motor nucleus can help reveal how the vagus
          comes to be topographically organized, and improve our understanding of how the
          vagus nerve is patterned more generally.
        </p>
      </section>

      <section className="writeup-section">
        <h2 className="writeup-heading">Data Collection</h2>
        <p>
          The data visualized in this project is the result of experiments Veronica
          conducted to assay the expression of different genes in the vagus motor nucleus.
          Using a technique called hybridization chain reaction (HCR), Veronica probed
          cells for expression of different Hox genes, which are a class of genes known to
          be important for neurodevelopmental patterning. Veronica performed these
          experiments at 2dpf and 3dpf, with the expectation that gene expression patterns
          can shift over developmental time. After probing with HCR, Veronica then used a
          confocal microscope to image the vagus motor nerve in n&ge;10 samples for each
          timepoint-gene combination. The resulting raw data were 4D TIFF image stacks,
          with dimensions x,y,z,c (where c is the color channel). In each stack, vagus
          motor neurons and 2 different probed genes are separated into 3 corresponding
          color channels. Probed genes are visualized as puncta (small dots) of expression
          in the vagus and surrounding tissues. Below is an example of a vagus motor
          nucleus at 3dpf (green) with expression of hoxc6b shown in magenta and hoxb5a
          shown in cyan. On the left is the neuron channel shown alone and on the right all
          three channels are shown overlaid:
        </p>
        <figure className="writeup-figure">
          <img src={vagusHcrExample} alt="Confocal image of a 3dpf vagus motor nucleus. Left: neuron channel alone in green. Right: all three channels overlaid, with hoxc6b in magenta and hoxb5a in cyan." />
        </figure>
        <p>
          In general, the question we wanted to address with this project is: can we
          summarize where (and when) different genes are expressed within the vagus motor
          nucleus? There are several features of this imaging data that make this
          challenging to address. Firstly, the shape of the vagus motor nucleus is
          irregular and its dimensions can vary significantly between individual animals
          and between individual sample preparations. Secondly, the probed genes are also
          expressed in tissues that surround the vagus, leading to background signal that
          can obscure the vagus-specific gene expression that we are interested in.
          Thirdly, there is an experimental limit to how many genes we can probe at the
          same time (in the same animal). Usually we can probe only 2 genes in the same
          animal, so if we want to directly compare the expression patterns of different
          genes in the motor nucleus, we would have to experimentally perform all of the
          necessary paired combinations &ndash; this is obviously untenable. To address
          these challenges, we decided to examine average gene expression patterns plotted
          onto a summary vagus nucleus (onto a common coordinate system). This would allow
          for robust in silico comparisons of gene expression patterns without needing to
          image thousands of additional vagus motor nuclei.
        </p>
      </section>

      <section className="writeup-section">
        <h2 className="writeup-heading">Data Processing &amp; Analysis</h2>
        <p>
          To generate a template vagus nucleus for each timepoint (2dpf and 3dpf),
          Veronica developed an image-processing pipeline consisting of the following
          steps: 1. A custom pixel classification algorithm built in ilastik was applied
          to automatically segment out vagus motor nuclei from all input image stacks
          (model available upon request). 2. Segmentation masks were applied to input
          stacks to create &ldquo;cut-outs&rdquo; of just vagus motor nuclei
          (vagus_holefill_and_mask.py). 3. A custom ANTsPy script was applied to
          iteratively register all &ldquo;cut-outs&rdquo; to each other in a groupwise
          fashion (vagus_groupwise_template_masked.py). Registration consisted of 3
          iterations of affine registration followed by 1 iteration of diffeomorphic
          registration (&ldquo;SyN&rdquo; algorithm); this was enough to reach convergence
          and produce an &ldquo;average-looking&rdquo; template vagus motor nucleus for
          2dpf and 3dpf.
        </p>
        <p>
          To calculate probabilistic expression domains for the various Hox genes,
          Veronica mapped gene expression onto the template volumes by applying the
          transforms calculated during template construction
          (apply_gene_channel_transforms.py). She then applied a custom Python script to
          perform 3D kernel density estimation for each gene at a given timepoint
          (gene_expression_frequency_kde.py). This produced different 3D volumes of gene
          expression for different probability cutoffs. In our visualization, a probability
          cutoff of P &ge; 0.5 means that the displayed boundary encloses the region where
          gene expression was detected in at least 50% of sampled animals.
        </p>
        <p>
          Finally, to calculate regions of overlap and non-overlap for pairs of genes,
          Veronica applied a custom Python script to calculate the intersections and
          differences between KDE domains for all pairs of genes at the 50% probability
          level (gene_expression_pairwise_diff.py). For all of the code described in this
          section, Veronica used Claude code for code completion and debugging. The
          original conceptualization for the data processing &amp; analysis was done solely
          by Veronica, pulling on background knowledge of neuroanatomical analysis and
          image processing pipelines.
        </p>
      </section>

      <section className="writeup-section">
        <h2 className="writeup-heading">Visualization</h2>
        <p>
          Matt built the website to display the contours that were pre-computed by
          Veronica. A Python script (build.py) calculates .glb volumes for the raw vagus
          nerve templates at each timepoint, collects the contours from the directory they
          are saved into after preprocessing, and attaches some data to the contours like
          color and opacity. Then a web app built from React, typescript, and the three.js
          package (for the 3D viewers) displays the nerve volume with contours overlaid.
        </p>
        <p>
          The website has a number of features to make comparison of gene expression
          regions easier for a researcher. The main vagus template and gene expression
          contours are mapped onto freely-rotatable 3D volumes, so the user can explore
          regions from all different angles. In the upper viewer, there is a show all
          feature that displays all collected gene expressions at the P &ge; 0.5 level with
          labels so the user doesn&rsquo;t have to individually check where each gene will
          display. For analysis, we have limited users to viewing up to 3 genes at once to
          make viewing the overlap less confusing. We chose a 3-color palette of magenta,
          yellow, and cyan to be accessible to color-vision-deficient users. Once a gene is
          selected, a slider will appear underneath &ldquo;Probability Threshold&rdquo; to
          adjust the probability cutoff for that gene. Users can set different thresholds
          for each gene to make determinations about gene overlap at different confidence
          levels.
        </p>
        <p>
          In order to help make comparisons regarding overlap or non-overlap of different
          genes, we also provided a &ldquo;differences&rdquo; contour viewer, which
          visualizes the differences and intersections of probability densities for
          different genes. This makes it easier for users to see where gene expression
          differences exist, without having to mentally subtract or intersect 3D volumes.
          In the difference contour viewer, the probability threshold is frozen at P &ge;
          0.5 as either storing all difference contours or re-computing on the fly was too
          intensive. The user has the ability to toggle each colored region to make the
          viewer less cluttered. Here, we also used an accessible palette: blue and orange.
        </p>
        <p>
          Overall, we decided to keep the web view as conservative and streamlined as
          possible, in order to maintain faithful representation of the data and allow
          users to draw valid conclusions. Our biggest innovation was developing the
          image-processing pipeline required to visualize genes from different experiments
          onto a common coordinate system. With this viewer, users interested in vagus gene
          expression will be able to easily upload data from subsequent experiments and
          test hypotheses about gene expression and axon targeting. For example, as we
          highlighted in our FP demo, using this viewer we determined that the genes
          hoxc6b and hoxb5a are exclusive of each other at the 50% confidence level.
          Correlating with this, experimentally we found that vagus neurons that express
          hoxc6b target their axons to different places compared to neurons that express
          hoxb5a. We can continue to upload new genes to this browser to make more
          comparisons like this, and determine how different genes instruct vagus motor
          neurons where to target their axons.
        </p>
      </section>
    </article>
  );
}
