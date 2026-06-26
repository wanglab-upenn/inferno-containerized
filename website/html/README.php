<?php

require 'Parsedown.php';

$Parsedown = new Parsedown();

$theText = file_get_contents('README.md');

echo $Parsedown->text($theText);

?>