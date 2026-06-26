
<?php include "components/header-output.php";

#@apache_setenv('no-gzip', 1);
@ini_set('zlib.output_compression', 0);
@ini_set('implicit_flush', 1);

function test_input($data) {
    $data = trim($data);
    $data = stripslashes($data);
    $data = htmlspecialchars($data);
    return $data;
}

ignore_user_abort(true);
// TODO: clean up run ID if time limit is exceeded
set_time_limit(7200); // not sure this is doing anything to the system calls..
session_cache_limiter('nocache');
session_start();
// set up javascript stuff
echo "<script type=\"text/javascript\">";
echo "function bgshowhide(id) { var e = document.getElementById(id); e.style.display = (e.style.display == 'block') ? 'none' : 'block'; }";
echo "</script>";

// make sure output buffering is off before we start it
// this will ensure same effect whether or not ob is enabled already
while (ob_get_level()) {
    ob_end_flush();
}
// start output buffering
if (ob_get_length() === false) {
    ob_start();
}

// print_r(array_values($_FILES));
// echo nl2br("\n");
// print_r(array_values($_POST));
echo "<div class=\"warning center\">";
if (empty($_FILES["fileToUpload"]["name"]) && $_POST['file_upload']=="NONE" && ($_POST["rsIDs"]=="rs1234\r\nrs5678" || empty($_POST["rsIDs"]))) {
    exit("No file was uploaded, no default was chosen, and no rsIDs were uploaded!!");
}
echo "</div>";
// first check and parse all the optional arguments
$R2_thresh = $dist_thresh = $outprefix = "";
echo "<div class=\"parameters center\">";
// if($postvars['ld_expansion']=="yes") {
if($_POST['ld_expansion']=="yes") {
    if (!empty($_POST["R2_thresh"])) {
        $R2_thresh = test_input($_POST["R2_thresh"]);
        if(is_numeric($R2_thresh) && $R2_thresh >= 0 && $R2_thresh <= 1) {
            echo "R^2 threshold set to: " . "<span class=\"bold\">". $R2_thresh . "</span>";
        } else {
            echo "R^2 threshold must be numeric and between 0 and 1! Using default value of 0.7" . nl2br("\n");
            echo "Submitted value: " . $R2_thresh;
            $R2_thresh = "0.7";
        }
    } else {
        $R2_thresh = "0.7";
        echo "R^2 threshold set to: " . "<span class=\"bold\">" . $R2_thresh . "</span>";
    }
    echo "</div>";
    echo "<div class=\"parameters center\">";
    if (!empty($_POST["dist_thresh"])) {
        $dist_thresh = test_input($_POST["dist_thresh"]);
        if (!preg_match("/^[0-9]*$/", $dist_thresh)) {
            echo "Distance threshold must be numeric! Using default value of 500000" . nl2br("\n");
            echo "Submitted value: " . $dist_thresh;
            $dist_thresh = "500000";
        }
        else {
            echo "Distance threshold set to: " . "<span class=\"bold\">" . $dist_thresh . "</span>";
        }
    } else {
        $dist_thresh = "500000";
        echo "Distance threshold set to: " . "<span class=\"bold\">" . $dist_thresh . "</span>";
    }
} else {
    echo "Skipping LD expansion!";
    $R2_thresh = "1.0";
    $dist_thresh = "0";
}

echo "</div>";
// assign a unique identifier to this run and make a new folder
$this_id = substr(md5(rand()), 0, 7);
// $this_id = "PGC_SCZ2";
echo "<div class=\"parameters center\">";
echo "Identifier is: " . "<span class=\"identifier bold\">" . $this_id . "</span>";
echo "</div>";

// ??????????????????????????????????????????????????????????????????????????????????????????????????????????
// now define the outprefix, using this if necessary
if (!empty($_POST["outprefix"])) {
    // constrain to a safe charset (prevents path traversal into includes/paths)
    $outprefix = preg_replace('/[^A-Za-z0-9_-]/', '', test_input($_POST["outprefix"]));
    if ($outprefix === "") { $outprefix = $this_id; }
    echo "Prefix for output files set to " . $outprefix . nl2br("\n");
} else {
    $outprefix = $this_id;
}

$target_dir = "/var/www/html/output/user_data/" . $this_id . "/";
$full_log_file = $target_dir . "/" . $this_id . "_full_pipeline_log.txt";
// set up file upload / copying
mkdir($target_dir);
shell_exec("chmod a+wrx $target_dir");

// top priority is user input
ob_flush();
flush();
// ??????????????????????????????????????????????????????????????????????????????????????????????????????????

// include "/var/www/html/INFERNO_output_header.html";

echo "<div id=\"results\">";

echo "<h2 id=\"run-log-title\" class=\"subtitle\" data-collapse-summary>Run Log <span class=\"collapse-icon\"><i class=\"fa fa-plus\" aria-hidden=\"true\"></i><i class=\"fa fa-minus\" aria-hidden=\"true\"></i></span></h2>";
echo "<div id=\"run-log-result\" class=\"close\">";
// echo json_encode(htmlspecialchars($_POST['rsIDs']));
if (!empty($_FILES["fileToUpload"]["name"])) {
    // don't allow anything more than 100k (don't want too many SNPs..)
    if ($_FILES["fileToUpload"]["size"] > 100000) {
        echo "Too large";
        exit("Sorry, your file is too large (must be less than 100kb (~3,000 SNPs ).");
    }

    $target_file = $target_dir . preg_replace('/[^A-Za-z0-9._-]/', '_', basename($_FILES["fileToUpload"]["name"]));

    if (move_uploaded_file($_FILES["fileToUpload"]["tmp_name"], $target_file)) {
        echo "The file ". basename( $_FILES["fileToUpload"]["name"]). " has been uploaded.";
    } else {
        exit("Sorry, there was an error uploading your file.");
    }
} elseif (!(substr($_POST["rsIDs"], 0, 6)=="rs1234" || empty($_POST["rsIDs"]))) {
    // then try to parse custom rsIDs
    $target_file = $target_dir . $outprefix . "_custom_rsIDs.INFERNO_input.txt";
    echo "Looking up input rsIDs.. ";
    ob_flush();
    flush();
    // validate each token as an rsID and pass via escapeshellarg (was a shell-injection point)
    $raw = preg_split('/[\s,]+/', (string)($_POST['rsIDs'] ?? ''), -1, PREG_SPLIT_NO_EMPTY);
    $rsids = array_values(array_filter($raw, function ($x) { return preg_match('/^rs[0-9]+$/', $x); }));
    if (count($rsids) === 0) { exit("No valid rsIDs supplied (expected rs#### tokens)."); }
    $rsargs = implode(' ', array_map('escapeshellarg', $rsids));
    system('bash /var/www/html/lookup_user_rsIDs.sh ' . escapeshellarg($target_file) . ' ' . $rsargs);

    $num_found = exec("cat " . $target_file . " | wc -l");
    if($num_found == "0") {
        exit("Sorry, none of the input rsIDs were found in our database!");
    }
} else {
    // if we're using a default file, parse that — whitelist to a real file under default_inputs/
    $fu = (string)($_POST['file_upload'] ?? "");
    if (!preg_match('#^default_inputs/[A-Za-z0-9][A-Za-z0-9._-]*$#', $fu)) { exit("Invalid default selection."); }
    $src = realpath("/var/www/html/" . $fu);
    if ($src === false || strpos($src, "/var/www/html/default_inputs/") !== 0) { exit("Invalid default selection."); }
    $target_file = $target_dir . basename($fu);
    copy($src, $target_file);
}

$file_extension = pathinfo($target_file,PATHINFO_EXTENSION);
ob_flush();
echo nl2br("\n");

// check that the file is in INFERNO format
// echo nl2br(
    passthru('bash /var/www/html/check_INFERNO_input.sh ' . escapeshellarg($target_file) . ' 2>&1', $format_check_return)// )
        ;
// to avoid showing sensitive information in the browser
$var = ob_get_contents();
ob_end_clean(); 
if ($format_check_return != 0) {
    echo nl2br("\n");
    ob_flush();
    flush();
    exit("Format check failed!");
}

// validate the population against the known dropdown values (was a sed-injection point)
$allowed_pops = array("EUR","AFR","AMR","SAS","EAS");
$kg_pop = in_array($_POST["1kg_pop"] ?? "", $allowed_pops, true) ? $_POST["1kg_pop"] : "EUR";

// run through the pipeline via the containerized entrypoint, which renders the config from env
// (KG_POP/LD_THRESH/LD_AREA) and runs INFERNO.py in --cluster_system shell mode. $R2_thresh and
// $dist_thresh are already validated above (1.0/0 when LD expansion is off). No config copy/sed.
$env = 'INFERNO_DATA=/data HOME=/tmp'
     . ' KG_POP='    . escapeshellarg($kg_pop)
     . ' LD_THRESH=' . escapeshellarg((string)$R2_thresh)
     . ' LD_AREA='   . escapeshellarg((string)$dist_thresh);
$INFERNO_cmd = $env . ' /opt/inferno/entrypoint.sh '
     . escapeshellarg($target_file) . ' '
     . escapeshellarg($target_dir)  . ' '
     . escapeshellarg($outprefix)
     . ' 2>&1 | tee -a ' . escapeshellarg($full_log_file);
// $INFERNO_cmd = 'echo $PATH; sleep 10s; echo "hi"; sleep 10s; echo "hi"; sleep 10s; echo "hi";';
// echo $INFERNO_cmd;
echo nl2br("\n");

// move to the directory
chdir("/opt/inferno/code/INFERNO/");

echo nl2br("\n");
// add this job to the file containing all currently running IDs
$id_file = "/var/www/html/output/user_data/cur_run_IDs.txt";
file_put_contents($id_file, $this_id . "\n", FILE_APPEND | LOCK_EX);
// also add it to a file with the master list of run IDs
file_put_contents("/var/www/html/output/user_data/all_run_IDs.txt", $this_id . "\t" . date("Y-m-d\th:i:sa") . "\t" . $outprefix . "\t" . $_SERVER['REMOTE_ADDR'] . "\n", FILE_APPEND | LOCK_EX);

// now only run the pipeline if this is the first ID in that file
$cur_first_id = exec("head -1 " . $id_file);
$num_files = exec("cat " . $id_file . " | wc -l");
ob_flush();
while($cur_first_id != $this_id) {
    echo "Waiting for " . ($num_files-1) . " other pipeline runs to finish.. ".date("h:i:sa")."\n";
    ob_flush();
    flush();
    sleep(30);
    $cur_first_id = exec("head -1 " . $id_file);
    $num_files = exec("wc -l " . $id_file);
}

echo nl2br("\n");
echo 'Running pipeline';
echo nl2br("\n");
ob_flush();
flush();
// while(@ ob_end_flush());
echo "<pre>";
$INFERNO_proc = popen($INFERNO_cmd, 'r');
while (!feof($INFERNO_proc))
{
    // $s=fgets($INFERNO_proc);
    // echo "<p>$s\n";
    echo fread($INFERNO_proc, 1024);
    if( ob_get_level() > 0 ) ob_flush();
    flush();
}
echo "</pre>";
pclose($INFERNO_proc);

// echo "<div id=\"big-loader\" class=\"loader\"></div>";

echo nl2br("\n");
ob_flush();
flush();

echo nl2br("Processing and compressing results\n");

// remove this ID from the run ID file
exec("grep -v " . $this_id . " " . $id_file . " > " . $id_file . "_temp");
exec("mv " . $id_file . "_temp " . $id_file);

// compress the results
$compressed_out_file = "/var/www/html/output/user_data/" . $outprefix . "_results.tar.gz";
$compression_out = shell_exec("cd /var/www/html/output/user_data/; tar -czf " . $compressed_out_file  . " " . $this_id . "/; mv " . $compressed_out_file . " " . $this_id . "/");

// save the annotation count summary file
$summary_path = "user_data/" . $this_id . "/" . $outprefix . "_annotation_overlap_summary.txt";
shell_exec("cp /var/www/html/output/user_data/" . $this_id . "/summaries/" . $outprefix . "_annotation_overlap_summary.txt /var/www/html/output/" . $summary_path);

// remove other files besides plots
echo nl2br("Cleaning up output\n");
// first start with the top level directories
$dirs_to_remove = array("targetscan_miRNA_overlap", "fantom5_overlap", "unstranded_genomic_partition", "closest_gene", "dashr_ncrna_loci_overlap", "gtex_eqtl_overlap", "roadmap_chromhmm_states", "closest_fantom5_enh", "factorbook_overlap", "correlation_enh_targets", "summaries", "homer_motif_overlap", "ld_expansion");
foreach ($dirs_to_remove as $rm_dir) {
    echo nl2br("Cleaning up directory " . $rm_dir . "\n");
    $file_remove_out = shell_exec("rm -rf /var/www/html/output/user_data/" . $this_id . "/" . $rm_dir);
}
// now remove the tables in the analysis results
$analysis_dirs = array("closest_fantom5_enhs", "dashr_ncrna_loci_overlap", "factorbook_overlap", "fantom5_eqtl_chromHMM_overlap", "fantom5_overlap", "fantom5_roadmap_overlap", "gtex_eqtl_overlap", "homer_motif_overlap", "ld_stats", "roadmap_chromHMM", "targetscan_miRNA_overlap", "unstranded_genomic_partition");
foreach ($analysis_dirs as $rm_dir) {
    echo nl2br("Cleaning up analysis directory " . $rm_dir . "\n");
    $file_remove_out = shell_exec("rm -rf /var/www/html/output/user_data/" . $this_id . "/analysis_results/" . $rm_dir . "/tables/");
}

// allow users to hide the log file
// echo "<p><a href=\"javascript:bgshowhide('full_log_file')\">INFERNO Z</a>";



// ??????????????????????????????????????????????????????????????????????????????????????


echo "<div id=\"full_log_file\" style=\"display:none;width:100%\">";
echo "<pre>";
include "$full_log_file";
echo "</pre>";
echo "</div>";

echo "</div>";  // .close runLog

ob_flush();
flush();

// show summary of output
echo "<h2 id=\"summary-title\" class=\"subtitle open\" data-collapse-summary>Summary of results <span class=\"collapse-icon\"><i class=\"fa fa-plus\" aria-hidden=\"true\"></i><i class=\"fa fa-minus\" aria-hidden=\"true\"></i></span></h2>";
echo "<div id=\"summary-result\" class=\"close\">";
// pull out the summary script output of number of SNPs
$snp_count_output = shell_exec('grep -A5 "unique SNPs" ' . $full_log_file);
echo nl2br($snp_count_output);
// also show the timing of the pipeline
$timing_output = shell_exec('grep "Full INFERNO pipeline time" ' . $full_log_file);
echo nl2br($timing_output);

echo "</div>"; // .close summary

echo "<h2 id=\"download-result-title\" class=\"subtitle\" data-collapse-summary >Download Results <span class=\"collapse-icon\"><i class=\"fa fa-plus\" aria-hidden=\"true\"></i><i class=\"fa fa-minus\" aria-hidden=\"true\"></i></span></h2>";
echo "<div id=\"download-result\" class=\"close\">";
$output_path = "user_data/" . $this_id . "/";
$plot_path = "user_data/" . $this_id . "/" . $outprefix . "_plots.html";
echo "<p>Link to results directory: <a href=\"$output_path\" target=\"_blank\">$this_id</a> (will be kept for 1 week). Note that this directory only contains logs and plots; the full results are in the tar.gz file</p>";
echo "<p>Link to annotation overlap summary file: <a href=\"$summary_path\" target=\"_blank\">$this_id</a> (will be kept for 1 week)</p>";
echo "<p>Link to stand-alone result plot HTML page: <a href=\"$plot_path\" target=\"_blank\">$this_id</a> (will be kept for 1 week)</p>";
$tarball_path = "user_data/" . $this_id . "/" . $outprefix . "_results.tar.gz";
echo "<p>Link to tarball of full results: <a href=\"$tarball_path\">Download results (tar.gz)</a> (will be kept for 1 week)</p>";
echo "</div>"; // .close download

// show the plots
echo "<h2 id=\"plots-title\" class=\"subtitle\" data-collapse-summary >Plots <span class=\"collapse-icon\"><i class=\"fa fa-plus\" aria-hidden=\"true\"></i><i class=\"fa fa-minus\" aria-hidden=\"true\"></i></span></h2>";
echo "<div id=\"plots-result\" class=\"close\">";
// $page = ob_get_contents();
// echo "<p>Hover to preview plots, click to see hi-res image in the new window</p>";
// copy and edit the plot template for this run
$sed_cmd = "sed -e 's/RUN_ID/" . $this_id . "/g' /var/www/html/plot_output_template.html | sed -e 's/OUTPREFIX/" . $outprefix . "/g' | sed -e 's/DIST/" . $dist_thresh . "/g' | sed -e 's/R2/" . $R2_thresh . "/g' > /var/www/html/output/" . $plot_path;
$template_edit = shell_exec($sed_cmd);

include "/var/www/html/output/" . $plot_path;
  echo "</div>"; // .close plots
echo "</div>"; // #results

// var_dump(ob_get_clean());
?>
<script charset="utf-8">

$(document).ready(function (){
      $("#run-log-title").insertAfter("#plots-result");
      $("#run-log-title").show();
      $("#run-log-result").insertAfter("#run-log-title");
      $('#big-loader.loader').hide();
});

(function($) {

    $("#results").collapse({
      open: function() {
        this.slideDown(250);
      },
      close: function() {
        this.slideUp(250);
      }
    });
})( jQuery );
</script>

<?php
include "components/footer-output.php"; ?>
