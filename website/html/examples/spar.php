<?php
http_response_code(503);
header("Retry-After: 86400");
?><!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>INFERNO &mdash; submission temporarily offline</title>
<style>body{font-family:system-ui,sans-serif;max-width:640px;margin:4em auto;padding:0 1em;color:#222;line-height:1.5}a{color:#06c}</style>
</head><body>
<h1>Submission temporarily offline</h1>
<p>The interactive job-submission service is paused for maintenance.
Documentation, example outputs, and downloads remain available.</p>
<p><a href="/">&larr; Back to INFERNO home</a></p>
</body></html>
